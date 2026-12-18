import { expect, test } from '@playwright/test';
import { Sketcher } from './sketcher/wrappers/sketcher.js';
import {
  clear,
  clickItem,
  clickWidget,
  getExportedSmiles,
  getExportedText,
  moveAtom,
  requireRect,
  scene,
  waitAtoms,
} from './e2e_helpers.js';

// Regression tests for how the stereochemistry of a double bond responds to
// wedged, dashed, and wavy bonds next to it, and to edits elsewhere in the
// molecule.
//
// A double bond can be drawn as crossed, which means that its stereochemistry
// is unknown.  The Sketcher tracks this separately from the STEREOANY
// stereochemistry that RDKit also gives a double bond next to a wavy bond.
// RDKit writes a molblock with CFG=2 on the double bond in either case, so
// these tests also check how the double bond is drawn.

// (E)-styrylcyclopropane.  The bond indices are 0-based and follow the SMILES
// order:
//   4: the C=C double bond   5: the bond from the double bond to the ring
// Atom 0 is a benzene carbon on the far side of the molecule.
const E_STYRYL_CYCLOPROPANE = 'C1=CC=C(/C=C/C2CC2)C=C1';
const Z_STYRYL_CYCLOPROPANE = 'C1=CC=C(/C=C\\C2CC2)C=C1';
const STYRYL_CYCLOPROPANE_ATOM_COUNT = 11;
const STYRYL_DOUBLE_BOND = 4;
const STYRYL_RING_BOND = 5;
// The atoms at either end of STYRYL_RING_BOND
const STYRYL_DOUBLE_BOND_ATOM = 5;
const STYRYL_RING_ATOM = 6;

// Where the mouse can rest without hovering over, and so highlighting,
// anything on the canvas
const MOUSE_REST = { x: 1100, y: 40 };

/**
 * Return every bond in a V3000 molblock as {bond, order, begin, end, cfg}, with
 * 0-based bond and atom indices.  cfg is undefined for a bond without a CFG
 * value.
 */
function molblockBonds(molblock) {
  const lines = molblock.split(/\r?\n/);
  const blockStart = lines.indexOf('M  V30 BEGIN BOND');
  const blockEnd = lines.indexOf('M  V30 END BOND');
  if (blockStart === -1 || blockEnd === -1) {
    throw new Error(`No V3000 bond block found in:\n${molblock}`);
  }
  return lines.slice(blockStart + 1, blockEnd).map((line) => {
    const [, bond, order, begin, end, cfg] = line.match(
      /^M {2}V30 (\d+) (\d+) (\d+) (\d+)(?:.* CFG=(\d))?/,
    );
    return {
      bond: Number(bond) - 1,
      order: Number(order),
      begin: Number(begin) - 1,
      end: Number(end) - 1,
      cfg: cfg === undefined ? undefined : Number(cfg),
    };
  });
}

/**
 * Return the 0-based indices of the bonds that the Sketcher exports with
 * CFG=2, i.e. its wavy bonds and its double bonds with unknown stereochemistry
 */
async function unknownStereoBonds(page) {
  const bonds = molblockBonds(await getExportedText(page, 'MDL_MOLV3000'));
  return bonds.filter(({ cfg }) => cfg === 2).map(({ bond }) => bond);
}

/** Wait for the bonds that are exported with CFG=2 to be exactly the given ones */
async function expectUnknownStereoBonds(page, expected) {
  await expect
    .poll(() => unknownStereoBonds(page), { message: 'bonds with CFG=2' })
    .toEqual(expected);
}

/** @return a screenshot of the whole canvas, without any hover highlighting */
async function screenshotCanvas(page) {
  await page.mouse.move(MOUSE_REST.x, MOUSE_REST.y);
  const view = await requireRect(page, 'widget:view');
  return page.screenshot({
    clip: { x: view.x, y: view.y, width: view.width, height: view.height },
  });
}

/**
 * @return a function that takes a screenshot of the area where the given bond,
 * including any label on it, is currently drawn, without any hover
 * highlighting
 *
 * @param {import('@playwright/test').Page} page
 * @param {number} bond - the 0-based index of the bond
 */
async function bondScreenshotter(page, bond) {
  const rect = (await scene(page)).connectors.find((item) => item.index === bond);
  expect(rect, `visible bond ${bond}`).toBeTruthy();
  const padding = 5;
  const clip = {
    x: rect.x - padding,
    y: rect.y - padding,
    width: rect.width + 2 * padding,
    height: rect.height + 2 * padding,
  };
  return async () => {
    await page.mouse.move(MOUSE_REST.x, MOUSE_REST.y);
    return page.screenshot({ clip });
  };
}

/**
 * Make a change and wait for it to be drawn, so that a later screenshot can't
 * show a frame from before the change and pass for the wrong reason.
 *
 * @param {import('@playwright/test').Page} page
 * @param {() => Promise<void>} change - a change to what is drawn on the canvas
 * @param {string} description - what the change is, for failure messages
 */
async function changeAndWaitForRedraw(page, change, description) {
  const canvasBefore = await screenshotCanvas(page);
  await change();
  await expect
    .poll(async () => !(await screenshotCanvas(page)).equals(canvasBefore), {
      message: `${description} is drawn`,
    })
    .toBe(true);
}

/**
 * Make an edit that must not change how the given bond is drawn, and make sure
 * that it doesn't.
 *
 * @param {import('@playwright/test').Page} page
 * @param {number} bond - the 0-based index of the bond to check
 * @param {() => Promise<void>} edit - an edit that changes something else on
 *   the canvas
 */
async function expectBondUnchangedBy(page, bond, edit) {
  const screenshotBond = await bondScreenshotter(page, bond);
  const bondBefore = await screenshotBond();
  await changeAndWaitForRedraw(page, edit, 'the edit');
  const bondAfter = await screenshotBond();
  expect(bondAfter.equals(bondBefore), `bond ${bond} is drawn the same after the edit`).toBe(true);
}

/**
 * Make sure that the given bond has a stereo label, such as "(E)", by checking
 * that hiding stereo labels changes how the bond is drawn.  Stereo labels are
 * shown again afterwards.
 *
 * @param {Sketcher} sk
 * @param {import('@playwright/test').Page} page
 * @param {number} bond - the 0-based index of the bond to check
 */
async function expectBondStereoLabel(sk, page, bond) {
  const screenshotBond = await bondScreenshotter(page, bond);
  const withLabels = await screenshotBond();
  await sk.configure_view_menu('stereo_labels');
  try {
    await expect
      .poll(async () => !(await screenshotBond()).equals(withLabels), {
        message: `bond ${bond} has a stereo label`,
      })
      .toBe(true);
  } finally {
    await sk.configure_view_menu('stereo_labels');
  }
  // Wait for the labels to be drawn again, so that the caller doesn't see a
  // frame without them
  await expect
    .poll(async () => (await screenshotBond()).equals(withLabels), {
      message: 'stereo labels are shown again',
    })
    .toBe(true);
}

/** @return whether the SMILES has E/Z stereochemistry */
function hasDoubleBondStereo(smiles) {
  return /[/\\]/.test(smiles);
}

/**
 * Return the bonds of the current Sketcher contents that have a CFG value in a
 * V3000 export, i.e. wedges, dashes, wavy bonds, and double bonds with unknown
 * stereochemistry.
 */
async function stereoBonds(page) {
  const bonds = molblockBonds(await getExportedText(page, 'MDL_MOLV3000'));
  return bonds
    .filter(({ cfg }) => cfg !== undefined)
    .map(({ bond, begin, end, cfg }) => ({ bond, begin, end, cfg }));
}

test.describe('SKETCH-2944: wedges and dashes next to double bonds', () => {
  const WEDGE_CFG = 1;
  const DASH_CFG = 3;
  const CASES = [
    {
      isomer: 'E',
      smiles: E_STYRYL_CYCLOPROPANE,
      name: 'wedge',
      tool: 'stereo_bond1_btn',
      cfg: WEDGE_CFG,
    },
    {
      isomer: 'E',
      smiles: E_STYRYL_CYCLOPROPANE,
      name: 'dash',
      tool: 'stereo_bond2_btn',
      cfg: DASH_CFG,
    },
    {
      isomer: 'Z',
      smiles: Z_STYRYL_CYCLOPROPANE,
      name: 'wedge',
      tool: 'stereo_bond1_btn',
      cfg: WEDGE_CFG,
    },
    {
      isomer: 'Z',
      smiles: Z_STYRYL_CYCLOPROPANE,
      name: 'dash',
      tool: 'stereo_bond2_btn',
      cfg: DASH_CFG,
    },
  ];

  for (const { isomer, smiles, name, tool, cfg } of CASES) {
    test(`a ${name} next to a ${isomer} double bond keeps its stereochemistry`, async ({
      page,
    }) => {
      // These steps follow the SKETCH-2944 description, which wedges the bond
      // between the double bond and the cyclopropyl ring
      const sk = new Sketcher(page);
      await sk.open();
      await sk.import_menu('paste_in_text', smiles);
      await waitAtoms(page, STYRYL_CYCLOPROPANE_ATOM_COUNT);
      const initialSmiles = await getExportedSmiles(page);
      expect(hasDoubleBondStereo(initialSmiles)).toBe(true);
      await expectBondStereoLabel(sk, page, STYRYL_DOUBLE_BOND);

      // Make sure that the double bond keeps its stereochemistry and its label
      // with the wedge or dash pointing either way.  Clicking the bond again
      // with the same tool reverses it.
      await clickWidget(page, tool);
      for (const [begin, end] of [
        [STYRYL_DOUBLE_BOND_ATOM, STYRYL_RING_ATOM],
        [STYRYL_RING_ATOM, STYRYL_DOUBLE_BOND_ATOM],
      ]) {
        await changeAndWaitForRedraw(
          page,
          () => clickItem(page, 'bond', STYRYL_RING_BOND),
          `the ${name}`,
        );
        await expect
          .poll(() => stereoBonds(page), { message: `the ${name} from atom ${begin}` })
          .toEqual([{ bond: STYRYL_RING_BOND, begin, end, cfg }]);
        expect(await getExportedSmiles(page)).toBe(initialSmiles);
        await expectBondStereoLabel(sk, page, STYRYL_DOUBLE_BOND);
      }
    });
  }
});

test.describe('SKETCH-2945: wavy bonds next to double bonds', () => {
  let sk;

  test.beforeEach(async ({ page }) => {
    sk = new Sketcher(page);
    await sk.open();
  });

  const STYRYL_WAVY_BOND = STYRYL_RING_BOND;

  test('a wavy bond made in the Sketcher survives an unrelated edit', async ({ page }) => {
    // These steps follow recipe 1 of SKETCH-2945
    await sk.import_menu('paste_in_text', E_STYRYL_CYCLOPROPANE);
    await waitAtoms(page, STYRYL_CYCLOPROPANE_ATOM_COUNT);
    const initialSmiles = await getExportedSmiles(page);
    expect(hasDoubleBondStereo(initialSmiles)).toBe(true);
    await expectUnknownStereoBonds(page, []);

    // Making the bond next to the double bond wavy removes the E/Z
    // stereochemistry
    await sk.click_tool('single_either', true);
    await clickItem(page, 'bond', STYRYL_WAVY_BOND);
    await expectUnknownStereoBonds(page, [STYRYL_WAVY_BOND]);
    expect(hasDoubleBondStereo(await getExportedSmiles(page))).toBe(false);

    // Moving an atom on the other side of the molecule must not turn the
    // double bond into a crossed bond
    await expectBondUnchangedBy(page, STYRYL_DOUBLE_BOND, () => moveAtom(page, 0, 10, 10));
    await expectUnknownStereoBonds(page, [STYRYL_WAVY_BOND]);

    // Making the wavy bond plain again restores the E/Z stereochemistry.  A
    // crossed double bond would stay crossed instead.
    await clickWidget(page, 'single_bond_btn');
    await clickItem(page, 'bond', STYRYL_WAVY_BOND);
    await expectUnknownStereoBonds(page, []);
    expect(await getExportedSmiles(page)).toBe(initialSmiles);
  });

  // But-2-ene with a wavy bond (V2000 stereo flag 4) next to the double bond.
  // The bonds are 0: the wavy bond, 1: the double bond, 2: the plain bond to
  // atom 3.
  const WAVY_BUTENE = `
     RDKit          2D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  4
  2  3  2  0
  3  4  1  0
M  END
`;
  const WAVY_BUTENE_ATOM_COUNT = 4;
  const BUTENE_WAVY_BOND = 0;
  const BUTENE_DOUBLE_BOND = 1;

  test('a wavy bond from a molblock survives an unrelated edit', async ({ page }) => {
    // These steps follow recipe 2 of SKETCH-2945
    await sk.import_menu('paste_in_text', WAVY_BUTENE);
    await waitAtoms(page, WAVY_BUTENE_ATOM_COUNT);
    expect(hasDoubleBondStereo(await getExportedSmiles(page))).toBe(false);

    // Drawing a bond off the end of the molecule that doesn't have the wavy
    // bond must not turn the double bond into a crossed bond
    await expectBondUnchangedBy(page, BUTENE_DOUBLE_BOND, async () => {
      await clickWidget(page, 'single_bond_btn');
      await clickItem(page, 'atom', WAVY_BUTENE_ATOM_COUNT - 1);
      await waitAtoms(page, WAVY_BUTENE_ATOM_COUNT + 1);
    });
    expect(hasDoubleBondStereo(await getExportedSmiles(page))).toBe(false);

    // Making the wavy bond plain gives the double bond the E stereochemistry
    // of its coordinates.  A crossed double bond would stay crossed instead.
    await clickItem(page, 'bond', BUTENE_WAVY_BOND);
    await expectUnknownStereoBonds(page, []);
    expect(await getExportedSmiles(page)).toBe('C/C=C/CC');
  });
});

test.describe('SKETCH-2759: pasting crossed double bonds', () => {
  // Pent-2-ene, with a crossed double bond between atoms 1 and 2
  const V3000_CROSSED = `
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 5 4 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 4.885479 -0.300000 0.000000 0
M  V30 2 C 6.184517 0.450000 0.000000 0
M  V30 3 C 7.483555 -0.300000 0.000000 0
M  V30 4 C 8.782593 0.450000 0.000000 0
M  V30 5 C 10.081631 -0.300000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 3 CFG=2
M  V30 3 1 3 4
M  V30 4 1 4 5
M  V30 END BOND
M  V30 END CTAB
M  END
`;
  const V2000_CROSSED = `
     RDKit          2D

  5  4  0  0  0  0  0  0  0  0999 V2000
    4.8855   -0.3000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.1845    0.4500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.4836   -0.3000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.7826    0.4500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   10.0816   -0.3000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  3
  3  4  1  0
  4  5  1  0
M  END
`;
  const ATOM_COUNT = 5;
  const DOUBLE_BOND = 1;

  // Each input, along with the same structure without the crossed double bond
  const CASES = [
    {
      name: 'V3000 molblock',
      crossed: V3000_CROSSED,
      plain: V3000_CROSSED.replace(' CFG=2', ''),
    },
    {
      name: 'V2000 molblock',
      crossed: V2000_CROSSED,
      plain: V2000_CROSSED.replace('  2  3  2  3', '  2  3  2  0'),
    },
    { name: 'CXSMILES', crossed: 'CC=CCC |ctu:1|', plain: 'CC=CCC' },
  ];

  for (const { name, crossed, plain } of CASES) {
    test(`a crossed double bond from a ${name} stays crossed`, async ({ page }) => {
      const sk = new Sketcher(page);
      await sk.open();

      // Draw the reference: the same structure with a double bond that the
      // user crossed with the Double Cis or Trans Bond tool
      await sk.import_menu('paste_in_text', plain);
      await waitAtoms(page, ATOM_COUNT);
      await expectUnknownStereoBonds(page, []);
      await sk.click_tool('double_either', true);
      await clickItem(page, 'bond', DOUBLE_BOND);
      await expectUnknownStereoBonds(page, [DOUBLE_BOND]);
      const reference = await screenshotCanvas(page);
      await clear(page);

      // The pasted double bond must not be given E/Z stereochemistry, and it
      // must be drawn as crossed
      await sk.import_menu('paste_in_text', crossed);
      await waitAtoms(page, ATOM_COUNT);
      await expectUnknownStereoBonds(page, [DOUBLE_BOND]);
      expect(await getExportedSmiles(page)).toBe('CC=CCC');
      expect((await screenshotCanvas(page)).equals(reference), 'drawn as crossed').toBe(true);

      // An unrelated edit must not change any of that
      await expectBondUnchangedBy(page, DOUBLE_BOND, async () => {
        await clickWidget(page, 'single_bond_btn');
        await clickItem(page, 'atom', ATOM_COUNT - 1);
        await waitAtoms(page, ATOM_COUNT + 1);
      });
      await expectUnknownStereoBonds(page, [DOUBLE_BOND]);
      expect(await getExportedSmiles(page)).toBe('CC=CCCC');
    });
  }
});
