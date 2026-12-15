import { expect, test } from '@playwright/test';
import { getRect, loadStructure, point, requireRect, scene, waitAtoms } from './e2e_helpers.js';
import { loadDatabase, openMonomerSketcher } from './monomer_helpers.js';

// SKETCH-2903: hovering over a non-standard Monomer DB monomer shows a tool tip
// containing its structure and its symbol, name and natural analog. Standard
// monomers of the side bar buttons (including dR) don't get a tool tip.

test.beforeEach(async ({ page }) => {
  await openMonomerSketcher(page);
});
test.setTimeout(120_000);

const HELM = 'PEPTIDE1{A.[dA].O.[palAla].[am]}|RNA1{[dR](A)P}$$$$V2.0';

/** The text of the visible tool tip, or null if no tool tip is showing */
async function toolTipText(page) {
  return (await getRect(page, 'widget:qtooltip_label'))?.text ?? null;
}

/** Return the index of the monomer with the given label */
async function monomerIndex(page, label) {
  const atom = (await scene(page)).atoms.find((item) => item.label === label);
  expect(atom, `monomer ${label}`).toBeTruthy();
  return atom.index;
}

/**
 * Move the mouse to an empty corner of the canvas, wait for any tool tip to
 * disappear, and then hover over the given monomer
 */
async function hoverMonomer(page, label) {
  const target = await point(page, await monomerIndex(page, label));
  const view = await requireRect(page, 'widget:view');
  await page.mouse.move(view.x + 20, view.y + 20, { steps: 4 });
  await expect.poll(() => toolTipText(page)).toBe(null);
  await page.mouse.move(target.x, target.y, { steps: 4 });
}

/** Hover over the given monomer and check its tool tip */
async function expectToolTip(page, label, text) {
  await hoverMonomer(page, label);
  await expect.poll(() => toolTipText(page)).toContain(`<br>${text}</p>`);
  expect(await toolTipText(page)).toContain('<img');
  // the tool tip is tall enough to contain the structure image
  expect((await requireRect(page, 'widget:qtooltip_label')).height).toBeGreaterThan(80);
}

/** Hover over the given monomer and make sure that no tool tip appears */
async function expectNoToolTip(page, label) {
  await hoverMonomer(page, label);
  // Qt waits 700 ms before showing a tool tip
  await page.waitForTimeout(1500);
  expect(await toolTipText(page)).toBe(null);
}

test('SKETCH-2903: non-standard monomers show their structure, symbol, name and natural analog on hover', async ({
  page,
}) => {
  // palAla is a custom monomer, which must be in the Monomer DB to be imported
  await loadDatabase(page, 'palette_monomers.json');
  await loadStructure(page, HELM);
  await waitAtoms(page, 8);

  await expectToolTip(page, 'dA', 'dA: D-Alanine (A analog)');
  // pyrrolysine has no side bar button
  await expectToolTip(page, 'O', 'O: Pyrrolysine (K analog)');
  // a natural analog of X means there's no natural analog
  await expectToolTip(page, 'am', 'am: C-Terminal Amine');
  await expectToolTip(page, 'palAla', 'palAla: Palette alanine analog (A analog)');
  for (const label of ['A', 'dR', 'P']) {
    await test.step(`no tool tip for ${label}`, () => expectNoToolTip(page, label));
  }
});
