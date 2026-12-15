import { expect, test } from '@playwright/test';
import {
  clickWidget,
  focusCanvas,
  getExportedHelm,
  hoverAtom,
  loadStructure,
  scene,
  selectAll,
  waitAtoms,
  widgetState,
} from './e2e_helpers.js';
import { openMonomerSketcher } from './monomer_helpers.js';

// Keyboard shortcuts for monomers act on the hovered monomer or the selection.
// When those monomers belong on the side bar page that isn't showing (e.g. an
// amino acid while the nucleic acid page is showing), the shortcut is
// interpreted for their type and the side bar switches pages (SKETCH-2846).

test.beforeEach(async ({ page }) => {
  await openMonomerSketcher(page);
});

/**
 * Add a monomeric structure to the canvas and fit it in view
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} helm
 * @param {number} atomCount - the number of monomers in the structure
 */
async function loadMonomers(page, helm, atomCount) {
  await loadStructure(page, helm);
  await waitAtoms(page, atomCount);
  await clickWidget(page, 'fit_btn');
}

/**
 * Show the amino acid or nucleic acid page of the side bar
 *
 * @param {import('@playwright/test').Page} page
 * @param {'amino' | 'nucleic'} name
 */
async function showPage(page, name) {
  const button = `${name}_monomer_btn`;
  await clickWidget(page, button);
  await expect.poll(async () => (await widgetState(page, button)).checked).toBe(true);
}

/**
 * Return the model index of the monomer with the given label
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} label - the monomer's residue name, e.g. "A"
 */
async function monomerIndex(page, label) {
  const monomers = (await scene(page)).atoms.filter((atom) => atom.label === label);
  expect(monomers, `exactly one monomer labeled ${label}`).toHaveLength(1);
  return monomers[0].index;
}

/**
 * Hover over the monomer with the given label, then press a key
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} label - the monomer's residue name, e.g. "A"
 * @param {string} key
 */
async function pressKeyOverMonomer(page, label, key) {
  const index = await monomerIndex(page, label);
  // Focus first, since focusing can move the pointer
  await focusCanvas(page);
  await hoverAtom(page, index);
  await page.keyboard.press(key);
}

/**
 * Wait until the given side bar button is checked
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} name - a Qt objectName
 */
async function expectChecked(page, name) {
  await expect
    .poll(async () => (await widgetState(page, name)).checked, { timeout: 5000 })
    .toBe(true);
}

test.describe('Monomer keyboard shortcuts', () => {
  test('a shortcut mutates the hovered amino acid on the amino acid page', async ({ page }) => {
    await loadMonomers(page, 'PEPTIDE1{A}$$$$V2.0', 1);
    await showPage(page, 'amino');

    await pressKeyOverMonomer(page, 'A', 'c');

    await expect.poll(() => getExportedHelm(page), { timeout: 5000 }).toBe('PEPTIDE1{C}$$$$V2.0');
    await expectChecked(page, 'cys_btn');
  });

  test('SKETCH-2846: a shortcut mutates the hovered amino acid and switches to the amino acid page', async ({
    page,
  }) => {
    await loadMonomers(page, 'PEPTIDE1{A}$$$$V2.0', 1);
    await showPage(page, 'nucleic');

    await pressKeyOverMonomer(page, 'A', 'c');

    await expect.poll(() => getExportedHelm(page), { timeout: 5000 }).toBe('PEPTIDE1{C}$$$$V2.0');
    await expectChecked(page, 'amino_monomer_btn');
    await expectChecked(page, 'cys_btn');

    // a single undo reverts the mutation
    await page.keyboard.press('ControlOrMeta+z');
    await expect.poll(() => getExportedHelm(page), { timeout: 5000 }).toBe('PEPTIDE1{A}$$$$V2.0');
  });

  test('SKETCH-2846: a shortcut mutates the hovered nucleic acid base and switches to the nucleic acid page', async ({
    page,
  }) => {
    await loadMonomers(page, 'RNA1{R(A)P}$$$$V2.0', 3);
    await showPage(page, 'amino');

    await pressKeyOverMonomer(page, 'A', 'u');

    await expect.poll(() => getExportedHelm(page), { timeout: 5000 }).toBe('RNA1{R(U)P}$$$$V2.0');
    await expectChecked(page, 'nucleic_monomer_btn');
    await expectChecked(page, 'na_u_btn');
  });

  test('SKETCH-2846: a shortcut that does not apply to the hovered monomer ignores the hovered monomer', async ({
    page,
  }) => {
    // There's no amino acid shortcut for U, so the key acts as if the cursor
    // were over empty space
    await loadMonomers(page, 'PEPTIDE1{A}$$$$V2.0', 1);
    await showPage(page, 'nucleic');

    // The nucleic acid page starts with the RNA nucleotide tool, so U changes
    // that tool's base
    expect((await widgetState(page, 'na_rna_btn')).text).toBe('R(A)P');
    await pressKeyOverMonomer(page, 'A', 'u');
    await expect
      .poll(async () => (await widgetState(page, 'na_rna_btn')).text, { timeout: 5000 })
      .toBe('R(U)P');
    expect((await widgetState(page, 'na_rna_btn')).checked).toBe(true);

    // With a monomer tool active, U switches to the U monomer tool
    await clickWidget(page, 'na_n_btn');
    await expectChecked(page, 'na_n_btn');
    await pressKeyOverMonomer(page, 'A', 'u');
    await expectChecked(page, 'na_u_btn');

    expect((await widgetState(page, 'nucleic_monomer_btn')).checked).toBe(true);
    expect(await getExportedHelm(page)).toBe('PEPTIDE1{A}$$$$V2.0');
  });

  test('SKETCH-2846: a shortcut mutates selected amino acids and switches to the amino acid page without switching tools', async ({
    page,
  }) => {
    await loadMonomers(page, 'PEPTIDE1{A.G.L}$$$$V2.0', 3);
    await showPage(page, 'nucleic');
    await selectAll(page);
    const selectToolChecked = (await widgetState(page, 'select_tool_btn')).checked;

    await focusCanvas(page);
    await page.keyboard.press('c');

    await expect
      .poll(() => getExportedHelm(page), { timeout: 5000 })
      .toBe('PEPTIDE1{C.C.C}$$$$V2.0');
    await expectChecked(page, 'amino_monomer_btn');
    expect((await widgetState(page, 'select_tool_btn')).checked).toBe(selectToolChecked);
    expect((await widgetState(page, 'cys_btn')).checked).toBe(false);
  });
});
