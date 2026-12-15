#pragma once

#include <string>

#include <boost/shared_ptr.hpp>

#include "schrodinger/sketcher/definitions.h"

namespace RDKit
{
class ROMol;
class RWMol;
} // namespace RDKit

namespace schrodinger
{
namespace sketcher
{

/**
 * Prepare an RDKit molecule for use in the sketcher, including generation
 * of 2D coordinates and certain updates dealing with stereochemistry.
 *
 * @param mol The molecule to prepare for use in the sketcher
 */
SKETCHER_API void prepare_mol(RDKit::ROMol& mol);

/**
 * Clear STEREOANY left behind when a selection excludes a wavy neighbor.
 * Only use on Sketcher molecules, where EITHERDOUBLE identifies crossed bonds.
 */
void clear_orphaned_double_bond_stereo(RDKit::ROMol& mol);

/**
 * Parse an extended SMILES string, such as a SMILES monomer's residue name or a
 * monomer's SMILES from the monomer database, and prepare the resulting
 * molecule with prepare_mol(). The SMILES is used as-is, so any capping groups
 * and atom-map numbers are kept.
 *
 * @param smiles The extended SMILES to parse
 * @return The prepared molecule, or nullptr if the SMILES can't be parsed or
 * the molecule can't be prepared. This never throws.
 */
SKETCHER_API boost::shared_ptr<RDKit::RWMol>
get_prepared_mol_from_smiles(const std::string& smiles);

/**
 * Update an RDKit molecule after any change is made to its underlying
 * chemistry. This includes any add/update/delete operations on atoms, bonds,
 * and sgroups.
 *
 * @param mol The molecule to update
 */
SKETCHER_API void update_molecule_on_change(RDKit::RWMol& mol);

} // namespace sketcher
} // namespace schrodinger
