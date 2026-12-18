/* -------------------------------------------------------------------------
 * Declares schrodinger::rdkit_extensions:: miscellaneous mol operations
 *
 * Copyright Schrodinger LLC, All Rights Reserved.
 --------------------------------------------------------------------------- */

#pragma once

#include <boost/shared_ptr.hpp>
#include <optional>
#include <string>
#include <unordered_set>
#include <vector>

#include "schrodinger/rdkit_extensions/definitions.h"

// Forward declarations:
namespace RDKit
{
class Atom;
class ROMol;
class RWMol;
} // namespace RDKit

namespace schrodinger
{
namespace rdkit_extensions
{

/**
 * Level of RDKit sanitization to apply
 *
 * FULL indicates all possible sanitization routines
 *
 * PARTIAL indicates only the following MolOps:: operations are performed:
 * - clear out any cached properties on atoms/bonds and update computed ones
 * - symmetrize SSSR
 * - set conjugation
 * - set hybridization
 * - adjust Hydrogen counts
 */
enum class Sanitization { FULL, PARTIAL };

/**
 * @param mol rdkit mol
 * @param sanitization what level of sanitization to apply
 */
RDKIT_EXTENSIONS_API void
apply_sanitization(RDKit::RWMol& mol,
                   Sanitization sanitization = Sanitization::FULL);

/**
 * Adds all explicit hydrogens generating coordinates for each.
 * @param atom_ids vector of atom indexes where Hs should be added; if the
 *                  vector is empty, hydrogens will be added to the entire mol
 */
RDKIT_EXTENSIONS_API void addHs(RDKit::RWMol& rdk_mol,
                                std::vector<unsigned int> atom_ids = {});

/**
 * Removes hydrogens based on a common standard of what can be removed.
 * RDKit records a removed H as a fixed H count on some heavy atoms (e.g.
 * stereocenters). Those counts are converted to implicit Hs where possible;
 * see make_redundant_h_counts_implicit.
 * @param rdk_mol rdkit mol
 */
RDKIT_EXTENSIONS_API void removeHs(RDKit::RWMol& rdk_mol);

/**
 * Overload to remove only the Hs that are either included in the vector of
 * ints, or attached to atoms in the list. As with the other overload, fixed H
 * counts left behind by the removal are converted to implicit Hs where
 * possible.
 * @param rdk_mol rdkit mol
 * @param atom_ids vector of atom indexes where Hs should be removed
 *
 * @note atom_ids will be sorted and uniqued
 */
RDKIT_EXTENSIONS_API void removeHs(RDKit::RWMol& rdk_mol,
                                   std::vector<unsigned int> atom_ids);

/**
 * Let RDKit infer the H count of each heavy atom that has a fixed (explicit)
 * H count, as long as RDKit would infer the same number of Hs. This changes
 * only the H counts stored on heavy atoms; hydrogen atoms that are part of the
 * molecular graph are neither added nor removed.
 *
 * A fixed H count doesn't change when a bond is added to the atom, while an
 * implicit one does. The following atoms are left unchanged, since their H
 * counts can't be safely inferred:
 * - query atoms and atoms with a query bond
 * - radicals
 * - aromatic heteroatoms, where the H count can specify the tautomer or
 *   protonation state, as in [nH] and [nH+]
 * - atoms where RDKit would infer a different H count, as in [CH4]C or [PH4]C
 *
 * @param mol The molecule to update
 * @pre The molecule's property cache is up to date.
 */
RDKIT_EXTENSIONS_API void make_redundant_h_counts_implicit(RDKit::ROMol& mol);

/**
 * Remove fixed Hs from an atom, one at a time, until it no longer has a
 * valence violation. Use this after an edit, such as adding a bond, leaves an
 * atom with too many fixed Hs, as in a pyrrole [nH] with a new substituent.
 * If removing all of the fixed Hs doesn't resolve the violation, the atom is
 * left unchanged. If it does, the remaining H count is made implicit under the
 * same rules as make_redundant_h_counts_implicit. Query atoms are left
 * unchanged.
 *
 * @param[in,out] atom The atom to update. Its property cache must be up to
 * date.
 */
RDKIT_EXTENSIONS_API void
release_h_count_causing_valence_violation(RDKit::Atom& atom);

/**
 * RDKit can't infer the H count of an aromatic heteroatom, as in the [nH] of
 * pyrrole, so an edit that frees up valence on one, such as removing a
 * substituent or neutralizing a charge, would otherwise leave the atom without
 * enough Hs to kekulize. To detect this, call this before the edit, then pass
 * the result to restore_aromatic_heteroatom_h_count after the edit.
 *
 * @param atom The atom to check. Its property cache must be up to date.
 * @return The valence of the atom's non-aromatic bonds, plus its fixed Hs and
 * radical electrons, minus its formal charge. std::nullopt if the atom isn't
 * an aromatic heteroatom, or if it or any of its bonds is a query.
 */
RDKIT_EXTENSIONS_API std::optional<int>
get_aromatic_heteroatom_h_balance(const RDKit::Atom& atom);

/**
 * Add fixed Hs to an aromatic heteroatom until its H balance is back to its
 * value from before an edit, as in a pyrrole N that loses a substituent. The
 * atom is left unchanged if its balance didn't decrease, if it's no longer an
 * aromatic heteroatom, or if the added Hs would cause a valence violation.
 * This never removes Hs; see release_h_count_causing_valence_violation for
 * that.
 *
 * @param[in,out] atom The atom to update. Its property cache must be up to
 * date.
 * @param h_balance_before_edit The value of get_aromatic_heteroatom_h_balance
 * from before the edit
 */
RDKIT_EXTENSIONS_API void
restore_aromatic_heteroatom_h_count(RDKit::Atom& atom,
                                    int h_balance_before_edit);

//
// Helper api to extract a subgraph from an ROMol. Bonds, substance groups and
// stereo groups are only extracted to the subgraph if all participant atoms
// are selected by the `atom_ids` parameter.
//
// @param mol starting mol
// @param atom_ids the indices of atoms to extract. If an atom index falls
//                 outside of the acceptable atom indices, it is ignored.
// @param sanitize whether to sanitize the extracted mol.
//
RDKIT_EXTENSIONS_API boost::shared_ptr<RDKit::RWMol>
ExtractMolFragment(const RDKit::ROMol& mol,
                   const std::vector<unsigned int>& atom_ids,
                   bool sanitize = true);

//
// Helper api to merge two monomeric mols. This api renames polymer ids in
// mol2 to prevent them from clashing with polymer ids in mol1.
//
// @param mol1 rdkit mol
// @param mol2 rdkit mol
//
RDKIT_EXTENSIONS_API boost::shared_ptr<RDKit::ROMol>
CombineMonomericMols(const RDKit::ROMol& mol1, const RDKit::ROMol& mol2);

//
// Helper api to merge two mols with support for monomeristic mols.
//
// NOTE: If any of the inputs is a monomeristic mol, the output will be a
// monomeristic mol.
//
// @param mol1 rdkit mol
// @param mol2 rdkit mol
//
RDKIT_EXTENSIONS_API boost::shared_ptr<RDKit::ROMol>
CombineMols(const RDKit::ROMol& mol1, const RDKit::ROMol& mol2);

/**
 * Copies user-defined properties from source to dest, excluding computed
 * properties and internal metadata (HELM annotations, RDKit internals, etc.).
 *
 * @param source Source molecule
 * @param dest Destination molecule (existing properties will be overwritten)
 *
 * @note Used during atomistic <-> monomeric conversions to preserve user data
 */
RDKIT_EXTENSIONS_API void CopyMolProperties(const RDKit::ROMol& source,
                                            RDKit::ROMol& dest);

} // namespace rdkit_extensions
} // namespace schrodinger
