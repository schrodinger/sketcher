#include "schrodinger/sketcher/rdkit/monomer_database_update.h"

#include <algorithm>
#include <map>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>

#include <rdkit/GraphMol/Atom.h>
#include <rdkit/GraphMol/MonomerInfo.h>
#include <rdkit/GraphMol/ROMol.h>

#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"

namespace schrodinger
{
namespace sketcher
{

using rdkit_extensions::ChainType;
using rdkit_extensions::MonomerDatabase;

/**
 * The new identity of a monomer: the new HELM symbol or inline SMILES paired
 * with whether it's an inline SMILES
 */
using NewMonomerIdentity = std::pair<std::string, bool>;

/**
 * Determine the new identity of a non-SMILES monomer after a monomer database
 * update. See find_monomer_replacements_for_database for details.
 *
 * @return The new identity, or std::nullopt if the monomer should be left
 * unchanged
 */
static std::optional<NewMonomerIdentity> find_database_monomer_replacement(
    const std::string& symbol, const ChainType chain_type,
    const MonomerDatabase& new_db, const MonomerSmilesMap& definitions)
{
    const auto it = definitions.find({symbol, chain_type});
    if (it == definitions.end()) {
        // The symbol didn't refer to a known structure before the update, so
        // there's nothing to preserve
        return std::nullopt;
    }
    const auto& old_smiles = it->second;
    if (new_db.getMonomerSmiles(symbol, chain_type) == old_smiles) {
        // Both databases store canonicalized SMILES, so this avoids
        // comparing structures for unchanged monomers
        return std::nullopt;
    }
    const auto matches = new_db.findAllMonomersBySmiles(old_smiles, chain_type);
    if (std::ranges::any_of(matches, [&symbol](const auto& match) {
            return match.symbol == symbol;
        })) {
        // The symbol still refers to an equivalent structure
        return std::nullopt;
    }
    if (!matches.empty()) {
        return NewMonomerIdentity(matches.front().symbol, false);
    }
    return NewMonomerIdentity(old_smiles, true);
}

/**
 * Determine the new identity of an inline SMILES monomer after a monomer
 * database update. See find_monomer_replacements_for_database for details.
 *
 * @return The new identity, or std::nullopt if the monomer should be left
 * unchanged
 */
static std::optional<NewMonomerIdentity>
find_smiles_monomer_replacement(const std::string& smiles,
                                const ChainType chain_type,
                                const MonomerDatabase& new_db)
{
    if (auto db_monomer = new_db.findMonomerBySmiles(smiles, chain_type)) {
        return NewMonomerIdentity(std::move(db_monomer->symbol), false);
    }
    return std::nullopt;
}

/**
 * Visit the monomers whose identities can change with the database.
 */
static void for_each_database_monomer(const RDKit::ROMol& monomer_mol,
                                      const auto& visit)
{
    for (const auto* atom : monomer_mol.atoms()) {
        bool is_smiles = false;
        std::string label;
        // Every monomer has a SMILES_MONOMER property, but non-monomer atoms
        // (e.g. atomistic atoms) don't
        if (!atom->getPropIfPresent(SMILES_MONOMER, is_smiles) ||
            !atom->getPropIfPresent(ATOM_LABEL, label) || label.empty() ||
            rdkit_extensions::is_dummy_atom(atom) ||
            atom->hasProp(MONOMER_LIST) ||
            dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
                atom->getMonomerInfo()) == nullptr) {
            continue;
        }
        ChainType chain_type;
        try {
            chain_type = rdkit_extensions::getChainType(*atom);
        } catch (const std::out_of_range&) {
            // Unknown polymer types such as BLOB do not have a monomer DB
            // namespace, so keep their monomers unchanged.
            continue;
        }

        if (!is_smiles &&
            rdkit_extensions::is_unknown_monomer(label, chain_type)) {
            continue;
        }
        visit(atom->getIdx(), label, chain_type, is_smiles);
    }
}

void cache_monomer_smiles(const RDKit::ROMol& mol, const MonomerDatabase& db,
                          MonomerSmilesMap& definitions)
{
    for_each_database_monomer(mol, [&](unsigned int, const std::string& label,
                                       ChainType chain_type, bool is_smiles) {
        if (is_smiles) {
            return;
        }
        MonomerKey key{label, chain_type};
        if (!definitions.contains(key)) {
            auto smiles = db.getMonomerSmiles(label, chain_type);
            if (smiles && !smiles->empty()) {
                definitions.emplace(std::move(key), std::move(*smiles));
            }
        }
    });
}

std::vector<MonomerReplacement>
find_monomer_replacements_for_database(const RDKit::ROMol& monomer_mol,
                                       const MonomerDatabase& new_db,
                                       const MonomerSmilesMap& definitions)
{
    // Molecules often repeat the same monomer, so only look up each symbol or
    // SMILES once
    std::map<std::tuple<std::string, ChainType, bool>,
             std::optional<NewMonomerIdentity>>
        replacement_cache;
    std::vector<MonomerReplacement> replacements;
    for_each_database_monomer(monomer_mol, [&](unsigned int idx,
                                               const std::string& label,
                                               ChainType chain_type,
                                               bool is_smiles) {
        auto [cache_it, inserted] = replacement_cache.try_emplace(
            std::make_tuple(label, chain_type, is_smiles));
        if (inserted) {
            cache_it->second =
                is_smiles
                    ? find_smiles_monomer_replacement(label, chain_type, new_db)
                    : find_database_monomer_replacement(label, chain_type,
                                                        new_db, definitions);
        }
        if (const auto& replacement = cache_it->second) {
            replacements.push_back(
                {idx, replacement->first, replacement->second});
        }
    });
    return replacements;
}

} // namespace sketcher
} // namespace schrodinger
