import { expect, test } from '@playwright/test';
import {
  canvasPoint,
  center,
  clear,
  clickPopupTool,
  clickSelector,
  clickWidget,
  closeDialog,
  contextMenuAction,
  dialogTitle,
  expectCursor,
  expectDialog,
  getExportedHelm,
  getRect,
  mouseClick,
  mouseDrag,
  pasteText,
  pixelColor,
  place,
  point,
  redo,
  replaceEditor,
  requireRect,
  scene,
  screenshotRegion,
  screenshotView,
  selectAll,
  undo,
  waitAtoms,
  widgetState,
} from './e2e_helpers.js';
import {
  BASE,
  BRANCHED_PEPTIDE,
  CHEM,
  PEPTIDE,
  connect,
  customMenu,
  defineCustom,
  expectAttachments,
  expectDrawingAttachments,
  openCustom,
  openMonomerSketcher,
} from './monomer_helpers.js';

test.beforeEach(async ({ page }) => {
  await openMonomerSketcher(page);
});
test.setTimeout(90_000);

test.describe('Custom menu — SKETCH-2884 / SKETCH-2886', () => {
  for (const [tab, action, title] of [
    ['amino_monomer_btn', 'Sketch Residue...', 'Define Custom Peptide Residue'],
    ['amino_monomer_btn', 'Draw Structure...', 'Define Custom Structure'],
    ['nucleic_monomer_btn', 'Sketch Base...', 'Define Custom Nucleic Acid Base'],
    ['nucleic_monomer_btn', 'Draw Structure...', 'Define Custom Structure'],
  ]) {
    test(`${tab}: ${action} opens ${title}`, async ({ page }) => {
      await clickWidget(page, tab);
      expect((await widgetState(page, 'custom_monomer_btn')).text).toBe('Custom');
      await customMenu(page);
      // Clicking opens the menu; a dialog opens only after choosing an action.
      expect(await dialogTitle(page)).toBe(null);
      expect((await scene(page)).popup.actions).toEqual([
        tab === 'amino_monomer_btn' ? 'Sketch Residue...' : 'Sketch Base...',
        '<separator>',
        'Draw Structure...',
      ]);
      await requireRect(
        page,
        `menu:${tab === 'amino_monomer_btn' ? 'Sketch Residue...' : 'Sketch Base...'}`,
      );
      await clickSelector(page, `menu:${action}`);
      await expectDialog(page, title);
      await closeDialog(page, 'Cancel');
      await expect.poll(() => dialogTitle(page)).toBe(null);
      expect((await widgetState(page, 'custom_monomer_btn')).checked).toBe(false);
      await waitAtoms(page, 0);
    });
  }

  test('click opens the current tab menu; button appearance follows hover and activation', async ({
    page,
  }) => {
    const rect = await requireRect(page, 'widget:custom_monomer_btn');
    await page.mouse.move(1000, 40);
    await screenshotRegion(
      page,
      'custom-palette.png',
      await requireRect(page, 'widget:monomeric_wdg'),
    );
    await screenshotRegion(page, 'custom-idle.png', rect);
    const pos = center(rect);
    await page.mouse.move(pos.x, pos.y);
    await screenshotRegion(page, 'custom-hover.png', rect);
    await customMenu(page);
    await clickSelector(page, 'menu:Sketch Residue...');
    await expectDialog(page, 'Define Custom Peptide Residue');
    await closeDialog(page, 'Cancel');
    await clickWidget(page, 'nucleic_monomer_btn');
    await customMenu(page);
    await clickSelector(page, 'menu:Sketch Base...');
    await expectDialog(page, 'Define Custom Nucleic Acid Base');
    await replaceEditor(page, BASE);
    await closeDialog(page);
    await expect
      .poll(async () => (await widgetState(page, 'custom_monomer_btn')).checked)
      .toBe(true);
    await page.mouse.move(1000, 40);
    await screenshotRegion(
      page,
      'custom-active.png',
      await requireRect(page, 'widget:custom_monomer_btn'),
    );
    await customMenu(page);
    // This crop also records menu separators and alignment.
    await screenshotRegion(page, 'custom-base-menu.png', (await scene(page)).popup);
    await page.keyboard.press('Escape');
  });
});

test.describe('Background haze — SKETCH-2919', () => {
  const HAZE = 'state:modal_dialog_haze';

  /** The color of a pixel once black at 25% opacity is drawn over it */
  function hazed(color) {
    return color.map((value) => Math.round((value * 191) / 255));
  }

  /** Wait until the page shows a color within rounding of the expected one */
  async function expectColor(page, pos, expected) {
    await expect
      .poll(async () => {
        const color = await pixelColor(page, pos);
        return Math.max(...color.map((value, i) => Math.abs(value - expected[i])));
      })
      .toBeLessThanOrEqual(2);
  }

  function contains(rect, pos) {
    return (
      pos.x >= rect.x &&
      pos.x < rect.x + rect.width &&
      pos.y >= rect.y &&
      pos.y < rect.y + rect.height
    );
  }

  for (const { action, setup, open, button } of [
    {
      action: 'Sketch Residue...',
      setup: async () => {},
      open: (page) => openCustom(page),
      button: 'Cancel',
    },
    {
      action: 'Edit Structure...',
      setup: (page) => pasteText(page, 'PEPTIDE1{A.G}$$$$V2.0'),
      open: async (page) => {
        await contextMenuAction(page, 'atom:0', 'Edit Structure...');
        await expectDialog(page, 'Edit Selected Peptide Residue');
      },
      button: 'OK',
    },
  ]) {
    test(`${action} hazes the main Sketcher until ${button} closes the dialog`, async ({
      page,
    }) => {
      await setup(page);
      await expect.poll(() => dialogTitle(page)).toBe(null);
      expect(await getRect(page, HAZE)).toBeNull();
      // Record the unhazed colors of the main View's corners, which are blank
      const view = await requireRect(page, 'widget:view');
      const inset = 8;
      const corners = [];
      for (const x of [view.x + inset, view.x + view.width - inset]) {
        for (const y of [view.y + inset, view.y + view.height - inset]) {
          corners.push({ pos: { x, y }, color: await pixelColor(page, { x, y }) });
        }
      }

      await open(page);
      // The haze covers the entire Sketcher, which fills the page
      const viewport = page.viewportSize();
      await expect
        .poll(() => getRect(page, HAZE))
        .toMatchObject({ x: 0, y: 0, ...viewport, visible: true });

      // The haze follows the Sketcher when the canvas is resized
      const smaller = { width: viewport.width - 100, height: viewport.height - 60 };
      await page.setViewportSize(smaller);
      await expect
        .poll(() => getRect(page, HAZE))
        .toMatchObject({ x: 0, y: 0, ...smaller, visible: true });
      await page.setViewportSize(viewport);
      await expect
        .poll(() => getRect(page, HAZE))
        .toMatchObject({ x: 0, y: 0, ...viewport, visible: true });

      // The haze darkens the main View outside of the dialog...
      const dialog = await requireRect(page, 'dialog:title');
      const outside = corners.find(({ pos }) => !contains(dialog, pos));
      expect(outside).toBeDefined();
      await expectColor(page, outside.pos, hazed(outside.color));
      // ...but the dialog is drawn on top of the haze, so its own blank View
      // isn't darkened. While the dialog is open, "widget:view" is its View.
      const dialogView = await requireRect(page, 'widget:view');
      const insideDialog = { x: dialogView.x + inset, y: dialogView.y + inset };
      expect(contains(dialog, insideDialog)).toBe(true);
      await expectColor(page, insideDialog, outside.color);

      await closeDialog(page, button);
      await expect.poll(() => dialogTitle(page)).toBe(null);
      await expect.poll(() => getRect(page, HAZE)).toBeNull();
      await expectColor(page, outside.pos, outside.color);
    });
  }
});

test.describe('Custom structure creation', () => {
  test('SKETCH-2741: draw a custom backbone with the atomistic and R-group tools', async ({
    page,
  }) => {
    await openCustom(page);
    const left = await canvasPoint(page, -60);
    const middle = await canvasPoint(page);
    const right = await canvasPoint(page, 60);
    await clickWidget(page, 'single_bond_btn');
    await mouseDrag(page, left, middle);
    await waitAtoms(page, 2);
    await mouseDrag(page, await point(page, 1), right);
    await waitAtoms(page, 3);
    for (const [number, index] of [
      [1, 0],
      [2, 2],
    ]) {
      await clickPopupTool(page, `rgroup${number}_btn`);
      const target = await point(page, index);
      await mouseClick(page, target.x, target.y);
    }
    expect(
      (await scene(page)).atoms
        .filter((atom) => atom.rgroup)
        .map((atom) => atom.rgroup)
        .sort(),
    ).toEqual([1, 2]);
    await closeDialog(page);
    await expectCursor(page, 'custom-peptide-cursor.png');
    await place(page);
    await waitAtoms(page, 1);
    await expectDrawingAttachments(page, 0, ['N', 'C'], 'C', ['C', 'N']);
    await screenshotView(page, 'custom-peptide-attachments.png');
    const target = await point(page, 0);
    await mouseClick(page, target.x, target.y);
    await waitAtoms(page, 2);
    const helm = await getExportedHelm(page);
    expect(helm).toMatch(/^PEPTIDE1\{/);
    // CXSMILES inside a monomer can itself contain '$', so do not split HELM
    // into sections at every dollar sign.
    expect(helm).toContain('].[');
    expect(helm.endsWith('}$$$$V2.0')).toBe(true); // implicit backbone
  });

  test('SKETCH-2741: R3/R4 labels depend on the side-chain chemistry', async ({ page }) => {
    await defineCustom(page, 'peptide', '*NC(C*)(C*)C(=O)* |$_R1;;;;_R3;;_R4;;;_R2$|');
    await place(page);
    await waitAtoms(page, 1);
    await expectDrawingAttachments(page, 0, ['N', 'C', 'X', 'R4'], 'C', ['C', 'N']);
    await clear(page);
    await defineCustom(page, 'peptide', '*NC(CS*)C(=O)* |$_R1;;;;;_R3;;;_R2$|');
    await place(page);
    await waitAtoms(page, 1);
    await expectDrawingAttachments(page, 0, ['N', 'C', 'S'], 'C', ['C', 'N']);
  });

  test('SKETCH-2825: custom bases expose a glycosidic site and create a hydrogen pair', async ({
    page,
  }) => {
    await defineCustom(page, 'base', BASE);
    await expectCursor(page, 'custom-base-cursor.png');
    await place(page);
    await waitAtoms(page, 1);
    await expectDrawingAttachments(page, 0, ['N1/9', 'H-bond'], 'H-bond', ['H-bond']);
    await screenshotView(page, 'custom-base-attachments.png');
    const target = await point(page, 0);
    await mouseClick(page, target.x, target.y);
    await waitAtoms(page, 2);
    expect(await getExportedHelm(page)).toMatch(/1:pair-1:pair/);
  });

  for (const tab of ['amino_monomer_btn', 'nucleic_monomer_btn']) {
    test(`SKETCH-2771: define and connect CHEM from ${tab}`, async ({ page }) => {
      await clickWidget(page, tab);
      await defineCustom(page, 'chem', CHEM);
      await expectCursor(page, `custom-chem-cursor-${tab}.png`);
      await place(page, -100);
      await place(page, 100);
      await waitAtoms(page, 2);
      await expectDrawingAttachments(page, 0, ['R1', 'R2', 'R3'], 'R1', ['R1', 'R1']);
      await screenshotView(page, `custom-chem-${tab}.png`);
      await clickWidget(page, 'covalent_or_disulfide_btn');
      await connect(page, 0, 'R2', 1, 'R1');
      const helm = await getExportedHelm(page);
      expect(helm).toMatch(/^CHEM1\{\[.*\]\}\|CHEM2\{\[.*\]\}\$/);
      expect(helm).toMatch(/CHEM1,CHEM2,1:R2-1:R1/);
    });
  }

  test('SKETCH-2741: accepting a custom residue mutates the current selection', async ({
    page,
  }) => {
    await pasteText(page, 'PEPTIDE1{A.G}$$$$V2.0');
    await selectAll(page);
    await defineCustom(page, 'peptide', PEPTIDE);
    const atoms = await waitAtoms(page, 2);
    expect(atoms.map((atom) => atom.label)).toEqual(['***', '***']);
    expect(await getExportedHelm(page)).toContain('].[');
    await undo(page);
    expect(await getExportedHelm(page)).toBe('PEPTIDE1{A.G}$$$$V2.0');
  });

  test('SKETCH-2826: empty/disconnected drawings cannot be accepted; duplicate R groups explain the error', async ({
    page,
  }) => {
    await openCustom(page);
    expect((await requireRect(page, 'dialog:OK')).enabled).toBe(false);
    await replaceEditor(page, 'CC.C');
    expect((await requireRect(page, 'dialog:OK')).enabled).toBe(false);
    await replaceEditor(page, '*C* |$_R1;;_R1$|');
    await closeDialog(page);
    await expectDialog(page, 'Invalid Attachment Points');
    expect((await widgetState(page, 'text_edit')).text).toBe(
      'Multiple R1 attachment points found. All attachment points must be unique.',
    );
    await closeDialog(page);
    await expectDialog(page, 'Define Custom Peptide Residue');
    await replaceEditor(page, PEPTIDE);
    await closeDialog(page);
    await place(page);
    await waitAtoms(page, 1);
  });
});

test.describe('Existing structure editing — SKETCH-2826 / SKETCH-2886', () => {
  for (const [type, smiles, title] of [
    ['peptide', PEPTIDE, 'Edit Selected Peptide Residue'],
    ['base', BASE, 'Edit Selected Nucleic Acid Base'],
    ['chem', CHEM, 'Edit Selected Structure'],
  ]) {
    test(`${type}: editor reopens the saved structure and Cancel discards atom edits`, async ({
      page,
    }) => {
      await defineCustom(page, type, smiles);
      await place(page);
      await waitAtoms(page, 1);
      const before = await getExportedHelm(page);
      await contextMenuAction(page, 'atom:0', 'Edit Structure...');
      await expectDialog(page, title);
      const original = (await scene(page)).atoms.map(({ element, rgroup }) => ({
        element,
        rgroup,
      }));
      expect(original.length).toBeGreaterThan(2);
      await replaceEditor(page, type === 'peptide' ? BRANCHED_PEPTIDE : '*CCC* |$_R1;;;;_R2$|');
      await closeDialog(page, 'Cancel');
      expect(await getExportedHelm(page)).toBe(before);
      await contextMenuAction(page, 'atom:0', 'Edit Structure...');
      await expectDialog(page, title);
      expect((await scene(page)).atoms.map(({ element, rgroup }) => ({ element, rgroup }))).toEqual(
        original,
      );
      await replaceEditor(page, type === 'peptide' ? BRANCHED_PEPTIDE : '*CCC* |$_R1;;;;_R2$|');
      await closeDialog(page);
      const after = await getExportedHelm(page);
      expect(after).not.toBe(before);
      if (type === 'peptide') {
        await clickWidget(page, 'covalent_or_disulfide_btn');
        await expectAttachments(page, 0, ['N', 'C', 'X']);
      }
      await undo(page);
      expect(await getExportedHelm(page)).toBe(before);
      await redo(page);
      expect(await getExportedHelm(page)).toBe(after);
    });
  }

  test('native alanine editing preserves the backbone and becomes a custom bead', async ({
    page,
  }) => {
    await pasteText(page, 'PEPTIDE1{A.G}$$$$V2.0');
    await contextMenuAction(page, 'atom:0', 'Edit Structure...');
    await expectDialog(page, 'Edit Selected Peptide Residue');
    const atoms = (await scene(page)).atoms;
    expect(
      atoms
        .filter((atom) => atom.rgroup)
        .map((atom) => atom.rgroup)
        .sort(),
    ).toEqual([1, 2]);
    expect(atoms.some((atom) => atom.element === 'N')).toBe(true);
    await replaceEditor(page, BRANCHED_PEPTIDE);
    await closeDialog(page);
    expect((await waitAtoms(page, 2)).map((atom) => atom.label)).toEqual(['***', 'G']);
    expect(await getExportedHelm(page)).toMatch(/\]\.G\}/);
  });
});
