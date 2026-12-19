#pragma once

#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <boost/container_hash/hash.hpp>

#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"

namespace RDKit
{
class ROMol;
} // namespace RDKit

namespace schrodinger
{
namespace rdkit_extensions
{
class MonomerDatabase;
} // namespace rdkit_extensions

namespace sketcher
{

using MonomerKey = std::pair<std::string, rdkit_extensions::ChainType>;
using MonomerSmilesMap =
    std::unordered_map<MonomerKey, std::string, boost::hash<MonomerKey>>;

/**
 * Remember the definitions of named monomers used by this molecule. Keep
 * earlier entries for other snapshots taken under the same database.
 */
SKETCHER_API void
cache_monomer_smiles(const RDKit::ROMol& mol,
                     const rdkit_extensions::MonomerDatabase& db,
                     MonomerSmilesMap& definitions);

/**
 * Determine which monomers in the given molecule need to change so that they
 * agree with the monomer database after a database update. Equivalence
 * between structures is determined by
 * MonomerDatabase::findAllMonomersBySmiles.
 *  - An inline SMILES monomer that is equivalent to a monomer in new_db is
 *    replaced with that database monomer.
 *  - A monomer whose symbol refers to a saved structure is left unchanged
 *    if new_db defines the same symbol with an equivalent structure.
 *    Otherwise, it is renamed to the preferred monomer in new_db with an
 *    equivalent structure, or, if there is no such monomer, it is replaced
 *    with an inline SMILES monomer using its saved SMILES.
 *  - Monomers without a saved definition are left unchanged.
 * Ambiguous monomers (i.e. monomer lists), repetition dummy atoms, monomers
 * in polymers without a monomer database namespace (e.g. BLOB), and
 * non-monomer atoms are always left unchanged.
 *
 * @param monomer_mol The molecule to examine
 * @param new_db The monomer database that the monomers should agree with
 * @param definitions The definitions in effect when the molecule was saved
 * @return The required replacements, in order of atom index
 */
[[nodiscard]] SKETCHER_API std::vector<MonomerReplacement>
find_monomer_replacements_for_database(
    const RDKit::ROMol& monomer_mol,
    const rdkit_extensions::MonomerDatabase& new_db,
    const MonomerSmilesMap& definitions);

} // namespace sketcher
} // namespace schrodinger
