import { expect, test } from '@playwright/test';
import {
  clickWidget,
  closeDialog,
  expectDialog,
  expectToolSet,
  getExportedHelm,
  getExportedSmiles,
  loadStructure,
  moveAtom,
  openSketcher,
  redo,
  scene,
  selectAll,
  undo,
  waitAtoms,
} from './e2e_helpers.js';
import { loadDatabase, openMonomerSketcher } from './monomer_helpers.js';

const AG = 'PEPTIDE1{A.G}$$$$V2.0';

async function positions(page) {
  return (await scene(page)).atoms.map(({ sceneX, sceneY }) => [sceneX, sceneY]);
}

async function moveAndRecord(page) {
  const before = await positions(page);
  await moveAtom(page, 0, 35, 65);
  await expect.poll(() => positions(page)).not.toEqual(before);
  return positions(page);
}

test.describe('SKETCH-2940 sidebar conversion', () => {
  test('recognizes a peptide from SMILES and keeps each layout through toggles and history', async ({
    page,
  }) => {
    await openSketcher(page);
    await loadStructure(page, 'C[C@H](N)C(=O)NCC(=O)O');
    await waitAtoms(page, 10);
    const smiles = await getExportedSmiles(page);
    const atoms = await moveAndRecord(page);

    await clickWidget(page, 'monomeric_btn');
    await expectToolSet(page, true);
    await waitAtoms(page, 2);
    expect(await getExportedHelm(page)).toBe(AG);
    const monomers = await moveAndRecord(page);

    async function checkLayout(monomeric) {
      await expectToolSet(page, monomeric);
      await expect.poll(() => positions(page)).toEqual(monomeric ? monomers : atoms);
      expect(await getExportedSmiles(page)).toBe(smiles);
    }

    await clickWidget(page, 'atomistic_btn');
    await checkLayout(false);
    await undo(page);
    await checkLayout(true);
    await redo(page);
    await checkLayout(false);
    await clickWidget(page, 'monomeric_btn');
    await checkLayout(true);
  });

  test('expands mutated residues instead of restoring the previous atoms', async ({ page }) => {
    await openMonomerSketcher(page);
    await loadStructure(page, AG);
    await waitAtoms(page, 2);
    await clickWidget(page, 'atomistic_btn');
    await waitAtoms(page, 10);
    await clickWidget(page, 'monomeric_btn');
    await waitAtoms(page, 2);
    await clickWidget(page, 'amino_monomer_btn');
    await selectAll(page);
    await clickWidget(page, 'cys_btn');
    await expect.poll(() => getExportedHelm(page)).toBe('PEPTIDE1{C.C}$$$$V2.0');
    const mutatedSmiles = await getExportedSmiles(page);

    await clickWidget(page, 'atomistic_btn');
    await expectToolSet(page, false);
    await waitAtoms(page, 13);
    expect(await getExportedSmiles(page)).toBe(mutatedSmiles);
  });

  test('an unsupported base pair leaves the monomeric tools and undo history intact', async ({
    page,
  }) => {
    await openMonomerSketcher(page);
    // The atomistic converter cannot assign hydrogen bonds to an A-A pair.
    await loadStructure(page, 'RNA1{R(A)P}|RNA2{R(A)P}$RNA1,RNA2,2:pair-2:pair$$$V2.0');
    await waitAtoms(page, 6);
    const helm = await getExportedHelm(page);
    await clickWidget(page, 'atomistic_btn');
    await expectDialog(page, 'Conversion Error');
    await closeDialog(page);
    await expectToolSet(page, true);
    expect(await getExportedHelm(page)).toBe(helm);
    await undo(page);
    await waitAtoms(page, 0);
  });

  test('a monomer database upload while atomistic updates the monomers restored by the next toggle', async ({
    page,
  }) => {
    await openMonomerSketcher(page);
    await loadDatabase(page, 'chem_monomers.json');
    await loadStructure(page, 'CHEM1{[CHM2]}$$$$V2.0');
    await waitAtoms(page, 1);
    expect(await getExportedSmiles(page)).toBe('CC');
    await clickWidget(page, 'atomistic_btn');
    await expectToolSet(page, false);
    await waitAtoms(page, 2);

    // CHM2 now names the former CHM3, and the former CHM2 is RenamedCHM2.
    // The atoms on the canvas don't use the database, so they stay the same.
    await loadDatabase(page, 'reassigned_chem_monomers.json');
    await waitAtoms(page, 2);
    expect(await getExportedSmiles(page)).toBe('CC');

    // Toggling back must not restore CHM2, which now names a different
    // structure
    await clickWidget(page, 'monomeric_btn');
    await expectToolSet(page, true);
    await waitAtoms(page, 1);
    expect(await getExportedHelm(page)).toBe('CHEM1{[RenamedCHM2]}$$$$V2.0');
    expect(await getExportedSmiles(page)).toBe('CC');
    await clickWidget(page, 'atomistic_btn');
    await expectToolSet(page, false);
    await waitAtoms(page, 2);
    expect(await getExportedSmiles(page)).toBe('CC');
  });
});
