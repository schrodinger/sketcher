import { expect } from '@playwright/test';
import path from 'node:path';
import {
  FIXTURES,
  clickSelector,
  clickWidget,
  closeDialog,
  dialogTitle,
  dismissPopup,
  expectDialog,
  getRect,
  holdPopup,
  hoverAtom,
  isWidgetVisible,
  mouseClick,
  mouseDrag,
  openSketcher,
  popupButtons,
  replaceEditor,
  requireRect,
  scene,
  widgetState,
} from './e2e_helpers.js';
import { Sketcher } from './sketcher/wrappers/sketcher.js';
import { setFilePickerResult } from './sketcher/wrappers/sketcher_wasm.js';

// Custom structures. None of these may match a monomer in the core monomer
// database (or in a test's custom monomer database), because a sketched
// structure that matches a database monomer becomes that monomer instead of a
// custom monomer (SKETCH-2869).
// beta-alanine
export const PEPTIDE = '*NCCC(=O)* |$_R1;;;;;;_R2$|';
export const BRANCHED_PEPTIDE = '*NC(C*)C(=O)* |$_R1;;;;_R3;;;_R2$|';
// N6-methyladenine
export const BASE = '*n1cnc2c(NC)ncnc21 |$_R1;;;;;;;;;;;$|';
export const CHEM = '*CC(*)C* |$_R1;;;_R2;;_R3$|';

export async function openMonomerSketcher(page) {
  const sk = await openSketcher(page);
  await clickWidget(page, 'monomeric_btn');
  return sk;
}

export async function customMenu(page) {
  await clickWidget(page, 'custom_monomer_btn');
  await expect.poll(async () => Boolean(await getRect(page, 'menu:Draw Structure...'))).toBe(true);
}

export async function openCustom(page, type = 'peptide') {
  if (type !== 'chem') {
    await clickWidget(page, type === 'peptide' ? 'amino_monomer_btn' : 'nucleic_monomer_btn');
  }
  await customMenu(page);
  await clickSelector(
    page,
    `menu:${type === 'chem' ? 'Draw Structure...' : type === 'peptide' ? 'Sketch Residue...' : 'Sketch Base...'}`,
  );
  await expectDialog(
    page,
    `Define Custom ${type === 'peptide' ? 'Peptide Residue' : type === 'base' ? 'Nucleic Acid Base' : 'Structure'}`,
  );
}

export async function defineCustom(page, type, smiles) {
  await openCustom(page, type);
  await replaceEditor(page, smiles);
  await closeDialog(page);
  await expect.poll(() => dialogTitle(page)).toBe(null);
}

export async function attachments(page, index) {
  await hoverAtom(page, index);
  // Hover items are created on a Qt event turn after mouse movement.
  await page.waitForTimeout(100);
  return (await scene(page)).attachments.filter((item) => item.owner === index);
}

export async function expectAttachments(page, index, labels) {
  await expect
    .poll(async () => (await attachments(page, index)).map((item) => item.text).sort())
    .toEqual([...labels].sort());
}

export async function expectDrawingAttachments(page, index, labels, previewLabel, hintLabels) {
  // Certification counts the default site's label on the hint connector.
  // Check the actual painted hint text as well as every remaining nubbin;
  // hydrogen bonds use one shared label instead of two endpoint labels.
  expect(labels).toContain(previewLabel);
  expect(hintLabels).toContain(previewLabel);
  await hoverAtom(page, index);
  await expect
    .poll(async () => {
      const state = await scene(page);
      expect(
        state,
        'WASM artifact must include hintConnections in the scene bridge',
      ).toHaveProperty('hintConnections');
      return {
        unbound: state.attachments
          .filter((item) => item.owner === index)
          .map((item) => item.text)
          .sort(),
        hints: state.hintConnections
          .filter((hint) => hint.owners.includes(index))
          .map((hint) => ({
            owners: [...hint.owners].sort((a, b) => a - b),
            labels: hint.labels.map((item) => item.text).sort(),
          })),
      };
    })
    .toEqual({
      unbound: labels.filter((label) => label !== previewLabel).sort(),
      hints: [{ owners: [index], labels: [...hintLabels].sort() }],
    });
}

export async function attachment(page, index, name) {
  let result;
  await expect
    .poll(
      async () => {
        result = (await attachments(page, index)).find((item) => item.name === name);
        return Boolean(result);
      },
      { message: `atom ${index} exposes ${name}` },
    )
    .toBe(true);
  return { x: result.hitX, y: result.hitY };
}

export async function connect(page, first, firstName, second, secondName) {
  const start = await attachment(page, first, firstName);
  const end = await attachment(page, second, secondName);
  await mouseDrag(page, start, end);
}

export async function loadDatabase(page, filename) {
  await setFilePickerResult(page, path.join(FIXTURES, filename));
  await new Sketcher(page).import_menu('load_monomer_database');
  await expectDialog(page, 'Monomer Database', 30000);
  await expect
    .poll(async () => (await widgetState(page, 'text_edit')).text)
    .toBe(`${filename} read successfully.`);
  await closeDialog(page);
  await expect.poll(() => dialogTitle(page)).toBe(null);
}

/** The objectName of the Monomer Database popup's table */
export const MONOMER_DB_TABLE = 'monomer_db_table';

export async function isMonomerDatabaseOpen(page) {
  return isWidgetVisible(page, 'monomer_db_popup');
}

/**
 * Open the Monomer Database popup from its side bar button, unless it's
 * already open
 */
export async function openMonomerDatabase(page) {
  if (await isMonomerDatabaseOpen(page)) return;
  await clickWidget(page, 'monomer_db_btn');
  await expect.poll(() => isMonomerDatabaseOpen(page)).toBe(true);
}

/**
 * Close the Monomer Database popup with its Close link, unless it's already
 * closed. A click outside the popup only dismisses it, so a test that needs to
 * click the canvas next should close the popup first.
 */
export async function closeMonomerDatabase(page) {
  if (!(await isMonomerDatabaseOpen(page))) return;
  await clickWidget(page, 'monomer_db_close_link');
  await expect.poll(() => isMonomerDatabaseOpen(page)).toBe(false);
}

/** Replace the open popup's search text by typing */
export async function searchMonomerDatabase(page, text) {
  await clickWidget(page, 'monomer_db_search_le');
  await page.keyboard.press('ControlOrMeta+a');
  await page.keyboard.press('Backspace');
  if (text) await page.keyboard.type(text, { delay: 10 });
  await expect.poll(async () => (await widgetState(page, 'monomer_db_search_le')).text).toBe(text);
}

/**
 * Return the open popup's table state: "rowCount", "headers", "selectedRow" and
 * "currentRow"
 */
export async function monomerDatabaseTable(page) {
  return requireRect(page, `widget:${MONOMER_DB_TABLE}`);
}

/**
 * Return a row of the open popup's table, after scrolling it into view, with
 * its "cells" (the visible columns' text), "selected" and "current" state
 */
export async function monomerDatabaseRow(page, row) {
  return requireRect(page, `table_row:${MONOMER_DB_TABLE}:${row}`);
}

/** Return the symbols in the open popup's table, in display order */
export async function monomerDatabaseSymbols(page) {
  const { rowCount } = await monomerDatabaseTable(page);
  const symbols = [];
  for (let row = 0; row < rowCount; row += 1) {
    symbols.push((await monomerDatabaseRow(page, row)).cells[0]);
  }
  return symbols;
}

/**
 * The core database's non-native peptide analogs (the analogs in the side
 * bar's long-press palettes, such as dA and meA), which the Monomer Database
 * table lists along with any custom monomers, keyed by symbol, with their
 * names
 */
export const CORE_ANALOG_NAMES = new Map([
  ['O', 'Pyrrolysine'],
  ['U', 'Selenocysteine'],
  ['dA', 'D-Alanine'],
  ['dC', 'D-Cysteine'],
  ['dD', 'D-Aspartic acid'],
  ['dE', 'D-Glutamic acid'],
  ['dF', 'D-Phenylalanine'],
  ['dH', 'D-Histidine'],
  ['dI', 'D-Isoleucine'],
  ['dK', 'D-Lysine'],
  ['dL', 'D-Leucine'],
  ['dM', 'D-Methionine'],
  ['dN', 'D-Asparagine'],
  ['dP', 'D-Proline'],
  ['dQ', 'D-Glutamine'],
  ['dR', 'D-Arginine'],
  ['dS', 'D-Serine'],
  ['dT', 'D-Threonine'],
  ['dV', 'D-Valine'],
  ['dW', 'D-Tryptophan'],
  ['dY', 'D-Tyrosine'],
  ['meA', 'N-Methyl-L-Alanine'],
  ['meC', 'N-Methyl-Cysteine'],
  ['meD', 'N-Methyl-L-Aspartic acid'],
  ['meE', 'N-Methyl-L-Glutamic acid'],
  ['meF', 'N-Methyl-Phenylalanine'],
  ['meG', 'Sarcosine (N-Methyl-Glycine)'],
  ['meH', 'N-Methyl-L-Histidine'],
  ['meI', 'N-Methyl-Isoleucine'],
  ['meK', 'N-Methyl-Lysine'],
  ['meL', 'N-Methyl-Leucine'],
  ['meM', 'N-Methyl-Methionine'],
  ['meN', 'N-Methyl-Asparagine'],
  ['meQ', 'N-2-Methyl-L-Glutamine'],
  ['meR', 'N-2-Methyl-L-Arginine'],
  ['meS', 'N-Methyl-L-Serine'],
  ['meT', 'N-Methyl-L-Threonine'],
  ['meV', 'N-Methyl-Valine'],
  ['meW', 'N-Methyl-L-Tryptophan'],
  ['meY', 'N-Methyl-L-Tyrosine'],
]);

/**
 * Return the symbols in the open popup's table, in display order, except for
 * the rows that show a core analog (see CORE_ANALOG_NAMES). A custom monomer
 * with a core analog's symbol, such as an RNA meA, is kept, since its name
 * differs.
 */
export async function monomerDatabaseSymbolsExceptCoreAnalogs(page) {
  const { rowCount } = await monomerDatabaseTable(page);
  const symbols = [];
  for (let row = 0; row < rowCount; row += 1) {
    const [symbol, name] = (await monomerDatabaseRow(page, row)).cells;
    if (CORE_ANALOG_NAMES.get(symbol) !== name) {
      symbols.push(symbol);
    }
  }
  return symbols;
}

/**
 * Return the row of the open popup's table that shows the given symbol, and
 * the given Type text ("Peptide", "Nucleic acid" or "Structure") if any, or -1
 */
export async function findMonomerDatabaseRow(page, symbol, type) {
  const { rowCount } = await monomerDatabaseTable(page);
  for (let row = 0; row < rowCount; row += 1) {
    const { cells } = await monomerDatabaseRow(page, row);
    if (cells[0] === symbol && (type === undefined || cells.includes(type))) {
      return row;
    }
  }
  return -1;
}

/**
 * Choose a monomer from the Monomer Database popup by searching for it and
 * clicking its row. Without a canvas selection this activates the monomer, and
 * with one it mutates the selection.
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} symbol - the monomer's symbol
 * @param {object} [options]
 * @param {string} [options.search] - the search text, the symbol by default
 * @param {string} [options.type] - the Type column text, to tell apart monomers
 *   that share a symbol
 * @param {boolean} [options.close] - whether to close the popup afterwards
 */
export async function chooseFromMonomerDatabase(
  page,
  symbol,
  { search = symbol, type, close = true } = {},
) {
  await openMonomerDatabase(page);
  await searchMonomerDatabase(page, search);
  let row = -1;
  await expect
    .poll(
      async () => {
        row = await findMonomerDatabaseRow(page, symbol, type);
        return row;
      },
      { message: `the Monomer Database lists ${symbol}` },
    )
    .toBeGreaterThanOrEqual(0);
  await clickSelector(page, `table_row:${MONOMER_DB_TABLE}:${row}`);
  if (close) await closeMonomerDatabase(page);
}

/**
 * Move the keyboard focus from the open popup's search box to its table with
 * Tab, which makes the table's first row current if no row is current. The tab
 * order is the search box, the filter button and then the table.
 */
export async function tabFromSearchToMonomerDatabaseTable(page) {
  await page.keyboard.press('Tab');
  await page.keyboard.press('Tab');
}

export async function isMonomerDatabaseFilterOpen(page) {
  return isWidgetVisible(page, 'monomer_db_filter_popup');
}

/**
 * Open the Monomer Database popup's filter popup from its filter button,
 * opening the Monomer Database popup first if needed
 */
export async function openMonomerDatabaseFilter(page) {
  await openMonomerDatabase(page);
  if (await isMonomerDatabaseFilterOpen(page)) return;
  await clickWidget(page, 'monomer_db_filter_btn');
  await expect.poll(() => isMonomerDatabaseFilterOpen(page)).toBe(true);
}

/** Close the filter popup with its x, unless it's already closed */
export async function closeMonomerDatabaseFilter(page) {
  if (!(await isMonomerDatabaseFilterOpen(page))) return;
  await clickWidget(page, 'filter_close_btn');
  await expect.poll(() => isMonomerDatabaseFilterOpen(page)).toBe(false);
}

/**
 * Open a combo box's dropdown, unless it's already open, and return the combo
 * box's state
 */
export async function openComboDropdown(page, combo) {
  if (!(await widgetState(page, combo)).open) {
    await clickWidget(page, combo);
    await expect.poll(async () => (await widgetState(page, combo)).open).toBe(true);
  }
  return widgetState(page, combo);
}

/**
 * Click an item of a combo box's dropdown, opening the dropdown first if
 * needed. A single-select combo box closes its dropdown, while a multi-select
 * one toggles the item and stays open.
 */
export async function clickComboItem(page, combo, text) {
  await openComboDropdown(page, combo);
  await clickSelector(page, `combo_item:${combo}:${text}`);
}

/**
 * Choose an item of one of the filter popup's single-select combo boxes
 * ("monomer_type_combo" or "natural_analog_combo")
 */
export async function chooseFilterItem(page, combo, text) {
  await clickComboItem(page, combo, text);
  await expect.poll(async () => (await widgetState(page, combo)).text).toBe(text);
  await expect.poll(async () => (await widgetState(page, combo)).open).toBe(false);
}

/**
 * Check or uncheck a polymer type ("Peptide", "Nucleic acid" or "Structure")
 * in the filter popup's polymer type dropdown, which stays open
 */
export async function setPolymerTypeChecked(page, text, checked) {
  const { items } = await openComboDropdown(page, 'polymer_type_combo');
  const item = items.find((candidate) => candidate.text === text);
  expect(item, `polymer type ${text}`).toBeDefined();
  if (item.checked === checked) return;
  await clickComboItem(page, 'polymer_type_combo', text);
  await expect
    .poll(
      async () =>
        (await widgetState(page, 'polymer_type_combo')).items.find(
          (candidate) => candidate.text === text,
        ).checked,
    )
    .toBe(checked);
}

/** Close the polymer type dropdown with Escape, unless it's already closed */
export async function closePolymerTypeDropdown(page) {
  if (!(await widgetState(page, 'polymer_type_combo')).open) return;
  await page.keyboard.press('Escape');
  await expect.poll(async () => (await widgetState(page, 'polymer_type_combo')).open).toBe(false);
}

/** The objectName of a long-press palette's Monomer Database entry */
export const PALETTE_MONOMER_DB_ENTRY = 'analog_monomer_db_btn';

/**
 * Return the objectNames of the buttons in a side bar button's long-press
 * palette, in rows from top to bottom, then dismiss the palette
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} button - the objectName of the side bar button
 */
export async function paletteNames(page, button) {
  const names = (await popupButtons(page, button)).map((item) => item.name);
  await dismissPopup(page);
  return names;
}

/**
 * Whether pressing and holding a side bar button opens a long-press palette.
 * Any palette that opens is dismissed.
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} button - the objectName of the side bar button
 */
export async function hasPalette(page, button) {
  await holdPopup(page, button);
  let open;
  try {
    // holdPopup() waits well past the press-and-hold delay
    open = ((await scene(page)).popup.buttons?.length ?? 0) > 0;
  } finally {
    await page.mouse.up();
  }
  if (open) await dismissPopup(page);
  return open;
}

/**
 * Press and hold a side bar button to open its long-press palette, then click
 * the palette's Monomer Database entry, which opens the Monomer Database popup
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} button - the objectName of the side bar button
 */
export async function openMonomerDatabaseFromPalette(page, button) {
  await holdPopup(page, button);
  try {
    let entry;
    await expect
      .poll(
        async () => {
          entry = (await scene(page)).popup.buttons?.find(
            (item) => item.name === PALETTE_MONOMER_DB_ENTRY,
          );
          return entry !== undefined;
        },
        { message: `${button}'s palette has a Monomer Database entry` },
      )
      .toBe(true);
    await mouseClick(page, entry.x + entry.width / 2, entry.y + entry.height / 2);
  } finally {
    await page.mouse.up();
  }
  await expect.poll(() => isMonomerDatabaseOpen(page)).toBe(true);
}
