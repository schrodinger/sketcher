import { expect, test } from '@playwright/test';
import {
  choosePopup,
  clickWidget,
  getExportedHelm,
  place,
  requireRect,
  waitAtoms,
  widgetState,
} from './e2e_helpers.js';
import {
  PALETTE_MONOMER_DB_ENTRY,
  closeMonomerDatabase,
  closeMonomerDatabaseFilter,
  expectAttachments,
  hasPalette,
  loadDatabase,
  monomerDatabaseRow,
  monomerDatabaseSymbols,
  openMonomerDatabase,
  openMonomerDatabaseFilter,
  openMonomerDatabaseFromPalette,
  openMonomerSketcher,
  paletteNames,
  searchMonomerDatabase,
} from './monomer_helpers.js';

// SKETCH-2827: the long-press palettes list core monomers only. A palette
// offers the Monomer Database popup, filtered to its natural analog, when that
// filter would show at least one monomer that the palette doesn't list.
// (SKETCH-2941: the table lists the core analogs, which the palettes also list.)

test.beforeEach(async ({ page }) => {
  await openMonomerSketcher(page);
});
test.setTimeout(120_000);

const CORE_SARCOSINE = 'Sarcosine (N-Methyl-Glycine)';

/** Whether a side bar button is styled to show a palette indicator */
async function hasPaletteIndicator(page, button) {
  return (await widgetState(page, button)).styleSheet.includes('menu-indicator');
}

/** Check whether the adenine button has a palette, and its palette's contents */
async function expectAdeninePalette(page, names) {
  const hasOne = names.length > 0;
  expect(await hasPalette(page, 'na_a_btn')).toBe(hasOne);
  expect(await hasPaletteIndicator(page, 'na_a_btn')).toBe(hasOne);
  expect((await widgetState(page, 'na_a_btn')).toolTip.includes('press & hold')).toBe(hasOne);
  if (hasOne) {
    expect(await paletteNames(page, 'na_a_btn')).toEqual(names);
  }
}

test('SKETCH-2827: palettes list core monomers, and offer the Monomer Database only for matching custom monomers', async ({
  page,
}) => {
  const coreAla = ['analog_A_btn', 'analog_dA_btn', 'analog_meA_btn'];
  // with no custom database, no palette has a Monomer Database entry, since the
  // table's only analogs are the palettes' core analogs, and a base, which is
  // its own only analog, has no palette at all
  expect(await paletteNames(page, 'ala_btn')).toEqual(coreAla);
  await clickWidget(page, 'nucleic_monomer_btn');
  await expectAdeninePalette(page, []);
  // the sugars list each other
  expect(await paletteNames(page, 'na_dr_btn')).toEqual(['na_analog_dR_btn', 'na_analog_R_btn']);

  // mixed_monomers.json has a peptide and an RNA monomer with the natural
  // analog A
  await loadDatabase(page, 'mixed_monomers.json');
  await expectAdeninePalette(page, ['na_analog_A_btn', PALETTE_MONOMER_DB_ENTRY]);
  await clickWidget(page, 'amino_monomer_btn');
  expect(await paletteNames(page, 'ala_btn')).toEqual([...coreAla, PALETTE_MONOMER_DB_ENTRY]);
  // custom monomers never join a palette
  expect(await paletteNames(page, 'cys_btn')).toEqual([
    'analog_C_btn',
    'analog_U_btn',
    'analog_dC_btn',
    'analog_meC_btn',
  ]);

  // a database without them removes the entries again
  await loadDatabase(page, 'empty_monomers.json');
  expect(await paletteNames(page, 'ala_btn')).toEqual(coreAla);
  await clickWidget(page, 'nucleic_monomer_btn');
  await expectAdeninePalette(page, []);
});

test('SKETCH-2827: a palette Monomer Database entry opens the popup at its side bar button, filtered to the analog', async ({
  page,
}) => {
  await loadDatabase(page, 'palette_monomers.json');
  // leave a search behind in the Monomer Database popup
  await openMonomerDatabase(page);
  await searchMonomerDatabase(page, 'pal');
  await closeMonomerDatabase(page);

  const cases = [
    // the table also lists the core analogs of A
    {
      button: 'ala_btn',
      page: 'amino',
      type: 'Peptide',
      analog: 'A',
      symbols: ['dA', 'meA', 'palAla'],
    },
    { button: 'na_a_btn', page: 'nucleic', type: 'Nucleic acid', analog: 'A', symbols: ['palAde'] },
    // dR's natural analog is R
    {
      button: 'na_dr_btn',
      page: 'nucleic',
      type: 'Nucleic acid',
      analog: 'R',
      symbols: ['palSugar'],
    },
  ];
  for (const { button, page: sideBarPage, type, analog, symbols } of cases) {
    await test.step(button, async () => {
      await clickWidget(page, `${sideBarPage}_monomer_btn`);
      // (pressing and holding the button activates it, as for any palette)
      await openMonomerDatabaseFromPalette(page, button);
      expect((await widgetState(page, 'monomer_db_search_le')).text).toBe('');
      expect(await monomerDatabaseSymbols(page)).toEqual(symbols);
      const count = symbols.length === 1 ? '1 match' : `${symbols.length} matches`;
      expect((await widgetState(page, 'monomer_db_match_count_lbl')).text).toBe(count);

      // the popup is at the side bar's Monomer Database button, not at the
      // palette
      const anchor = await requireRect(page, 'widget:monomer_db_btn');
      const popup = await requireRect(page, 'widget:monomer_db_popup');
      expect(popup.x).toBe(anchor.x);
      expect(
        popup.y === anchor.y + anchor.height || popup.y + popup.height === anchor.y,
        'the popup is directly below or above the button',
      ).toBe(true);

      // exactly the palette's polymer type and natural analog
      await openMonomerDatabaseFilter(page);
      expect((await widgetState(page, 'polymer_type_combo')).text).toBe(type);
      expect((await widgetState(page, 'monomer_type_combo')).text).toBe('Any');
      expect((await widgetState(page, 'natural_analog_combo')).text).toBe(analog);
      expect((await widgetState(page, 'filters_applied_lbl')).text).toBe('2 filters applied');
      await closeMonomerDatabaseFilter(page);
      await closeMonomerDatabase(page);
      // opening the popup doesn't activate a database monomer
      expect((await widgetState(page, button)).checked).toBe(true);
      expect((await widgetState(page, 'monomer_db_last_used_btn')).checked).toBe(false);

      // a normal reopening keeps the filter
      await openMonomerDatabase(page);
      expect(await monomerDatabaseSymbols(page)).toEqual(symbols);
      await closeMonomerDatabase(page);
    });
  }
});

test('SKETCH-2827: a custom override of a core palette monomer changes its tooltips, not the palettes, and draws the custom definition', async ({
  page,
}) => {
  await choosePopup(page, 'gly_btn', 'meG');
  await expect.poll(async () => (await widgetState(page, 'gly_btn')).text).toBe('meG');
  expect((await widgetState(page, 'gly_btn')).toolTip.startsWith(CORE_SARCOSINE)).toBe(true);
  expect((await widgetState(page, 'analog_meG_btn')).toolTip).toBe(CORE_SARCOSINE);

  // palette_monomers.json overrides meG
  await loadDatabase(page, 'palette_monomers.json');
  const gly = await widgetState(page, 'gly_btn');
  expect(gly.text).toBe('meG');
  expect(gly.checked).toBe(true);
  expect(gly.toolTip.startsWith('Custom sarcosine')).toBe(true);
  expect((await widgetState(page, 'analog_meG_btn')).toolTip).toBe('Custom sarcosine');
  expect(await paletteNames(page, 'gly_btn')).toEqual(['analog_G_btn', 'analog_meG_btn']);

  // the custom meG only has a C-terminal attachment point, unlike the core one
  await place(page);
  expect((await waitAtoms(page, 1))[0].label).toBe('meG');
  expect(await getExportedHelm(page)).toBe('PEPTIDE1{[meG]}$$$$V2.0');
  await clickWidget(page, 'ala_btn');
  await expectAttachments(page, 0, ['C']);

  // the table lists the custom meG in place of the core one
  await openMonomerDatabase(page);
  for (const search of ['meG', 'sarcosine']) {
    await searchMonomerDatabase(page, search);
    expect(await monomerDatabaseSymbols(page)).toEqual(['meG']);
    expect((await monomerDatabaseRow(page, 0)).cells[1]).toBe('Custom sarcosine');
  }
  await closeMonomerDatabase(page);

  // removing the override restores the core metadata
  await loadDatabase(page, 'empty_monomers.json');
  await expect
    .poll(async () => (await widgetState(page, 'analog_meG_btn')).toolTip)
    .toBe(CORE_SARCOSINE);
  expect((await widgetState(page, 'gly_btn')).toolTip.startsWith(CORE_SARCOSINE)).toBe(true);
});
