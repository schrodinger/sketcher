import { expect, test } from '@playwright/test';
import { Sketcher } from './sketcher/wrappers/sketcher.js';
import {
  clickItem,
  clickWidget,
  getDrawingAreaCenter,
  getExportedSmiles,
  scene,
  setClipboardText,
  waitAtoms,
  waitForSketcherReady,
} from './e2e_helpers.js';

test.beforeEach(async ({ page }) => {
  await waitForSketcherReady(page);
});

test.describe('Import', () => {
  test('import molecule via API then extend by drawing', async ({ page }) => {
    // Import a molecule programmatically (the LiveDesign workflow)
    await page.evaluate(() => {
      Module.sketcher_import_text('C');
    });
    await expect.poll(() => getExportedSmiles(page), { timeout: 5000 }).toBe('C');

    // Fit the view so the imported atom is centered in the drawing area
    await clickWidget(page, 'fit_btn');

    // Use the drawing area center (not canvas center) to hit the atom
    const center = await getDrawingAreaCenter(page);

    // Draw a bond from the atom outward to extend the molecule
    await clickWidget(page, 'single_bond_btn');
    await page.mouse.move(center.x, center.y);
    await page.mouse.down();
    await page.mouse.move(center.x + 100, center.y, { steps: 10 });
    await page.mouse.up();

    await expect.poll(() => getExportedSmiles(page), { timeout: 5000 }).toBe('CC');
  });

  // Paste the SMILES, which has atomCount atoms, then use the single bond tool
  // to draw bonds from the given atom. After each bond, the atom should show a
  // valence error only if expected; a final bond that overloads the atom guards
  // against a check that passes vacuously. Returns the atoms as pasted.
  async function checkValenceErrorsForNewBonds(page, smiles, atomCount, atomIndex, expectedErrors) {
    const sk = new Sketcher(page);
    await setClipboardText(page, smiles);
    await sk.more_actions_menu('paste');
    const initialAtoms = await waitAtoms(page, atomCount);
    expect(initialAtoms[atomIndex].valenceError).toBe(false);
    await clickWidget(page, 'single_bond_btn');
    for (const [i, expectError] of expectedErrors.entries()) {
      const newAtomIndex = atomCount + i;
      await clickItem(page, 'atom', atomIndex);
      await waitAtoms(page, newAtomIndex + 1);
      expect((await scene(page)).connectors).toContainEqual(
        expect.objectContaining({ start: atomIndex, end: newAtomIndex }),
      );
      await expect
        .poll(async () => (await scene(page)).atoms[atomIndex].valenceError, {
          message: `valence error after adding atom ${newAtomIndex}`,
        })
        .toBe(expectError);
    }
    return initialAtoms;
  }

  test('SKETCH-2948: a fourth bond on a pasted stereocenter shows no valence error', async ({
    page,
  }) => {
    const stereocenter = 3;
    const atoms = await checkValenceErrorsForNewBonds(page, 'O=C(O)[C@@H]1CCCN1', 8, stereocenter, [
      false,
      true,
    ]);
    expect(atoms[stereocenter].chiralityText).toBeTruthy();
  });

  test('SKETCH-2948: a bond from a pasted pyrrole [nH] shows no valence error', async ({
    page,
  }) => {
    const nitrogen = 3;
    const atoms = await checkValenceErrorsForNewBonds(page, 'c1cc[nH]c1', 5, nitrogen, [
      false,
      true,
    ]);
    expect(atoms[nitrogen].element).toBe('N');
  });
});
