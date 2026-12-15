#define BOOST_TEST_MODULE monomer_database_update

#include <algorithm>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <boost/test/unit_test.hpp>
#include <fmt/format.h>
#include <rdkit/GraphMol/RWMol.h>

#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/local_monomer_db_fixture.h"
#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/sketcher/rdkit/monomer_database_update.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"
#include "schrodinger/sketcher/monomer_database_update_test_data.h"

// Use a temporary custom monomer database file so that the tests never read
// or overwrite the user's custom monomer database
BOOST_GLOBAL_FIXTURE(LocalMonomerDbFixture);

namespace schrodinger
{
namespace sketcher
{

using rdkit_extensions::ChainType;
using rdkit_extensions::Format;
using rdkit_extensions::MonomerDatabase;
using rdkit_extensions::to_rdkit;
using rdkit_extensions::to_string;

/**
 * @return The new identity of each replaced monomer, keyed by the monomer's
 * current label (i.e. its HELM symbol or inline SMILES). Note that every
 * monomer with the same label must be replaced the same way.
 */
static std::map<std::string, std::pair<std::string, bool>>
get_replacements_by_label(const RDKit::ROMol& mol,
                          const std::vector<MonomerReplacement>& replacements)
{
    std::map<std::string, std::pair<std::string, bool>> replacements_by_label;
    for (const auto& replacement : replacements) {
        const auto label = mol.getAtomWithIdx(replacement.atom_idx)
                               ->getProp<std::string>(ATOM_LABEL);
        const auto new_identity =
            std::make_pair(replacement.helm_symbol, replacement.is_smiles);
        const auto [it, inserted] =
            replacements_by_label.emplace(label, new_identity);
        BOOST_TEST((it->second == new_identity));
    }
    return replacements_by_label;
}

/**
 * The unknown residue symbols are specific to their polymer types.
 * Peptide N, for example, is asparagine.
 */
BOOST_AUTO_TEST_CASE(test_cache_monomer_smiles_unknown_residues)
{
    ResetMonomerDatabase reset_db;
    auto& db = MonomerDatabase::instance();
    db.resetMonomerDefinitions();
    const auto mol =
        to_rdkit("PEPTIDE1{X.N}|RNA1{R(N)P}$$$$V2.0", Format::HELM);
    MonomerSmilesMap definitions;
    cache_monomer_smiles(*mol, db, definitions);
    BOOST_TEST(!definitions.contains({"X", ChainType::PEPTIDE}));
    BOOST_TEST(!definitions.contains({"N", ChainType::RNA}));
    BOOST_TEST(definitions.contains({"N", ChainType::PEPTIDE}));
    BOOST_TEST(
        find_monomer_replacements_for_database(*mol, db, definitions).empty());
}

/**
 * Replacing the custom monomer database renames, converts to inline SMILES, or
 * converts from inline SMILES the monomers that the update affects
 */
BOOST_AUTO_TEST_CASE(test_find_monomer_replacements_for_database)
{
    ResetMonomerDatabase reset_db;
    auto& db = MonomerDatabase::instance();
    BOOST_REQUIRE(
        db.loadMonomersFromJson(OLD_CUSTOM_MONOMERS_JSON).second.empty());
    const auto removed_smiles = db.getMonomerSmiles("Removed", ChainType::CHEM);
    BOOST_REQUIRE(removed_smiles.has_value());
    auto monomer_mol =
        to_rdkit(std::string(MONOMER_DATABASE_UPDATE_HELM), Format::HELM);
    MonomerSmilesMap definitions;
    cache_monomer_smiles(*monomer_mol, db, definitions);
    // Five custom definitions and native A. MyAla occurs twice and the
    // inline SMILES already carries its own structure.
    BOOST_TEST(definitions.size() == 6u);
    // nothing changes if the database doesn't change
    BOOST_TEST(
        find_monomer_replacements_for_database(*monomer_mol, db, definitions)
            .empty());
    // monomers that aren't in the old database are left alone
    const auto unknown_mol =
        to_rdkit("CHEM1{[Unknown]}|PEPTIDE1{X}$$$$V2.0", Format::HELM);

    cache_monomer_smiles(*unknown_mol, db, definitions);
    BOOST_TEST(definitions.size() == 6u);
    BOOST_REQUIRE(
        db.loadMonomersFromJson(NEW_CUSTOM_MONOMERS_JSON).second.empty());
    const auto replacements =
        find_monomer_replacements_for_database(*monomer_mol, db, definitions);
    const auto unknown_replacements =
        find_monomer_replacements_for_database(*unknown_mol, db, definitions);
    BOOST_TEST(unknown_replacements.empty());
    BOOST_TEST(std::ranges::is_sorted(replacements, {},
                                      &MonomerReplacement::atom_idx));
    const auto replacements_by_label =
        get_replacements_by_label(*monomer_mol, replacements);
    const std::map<std::string, std::pair<std::string, bool>> expected = {
        {"Moved", {"Moved2", false}},
        {"Reused", {"Reused2", false}},
        {"Removed", {*removed_smiles, true}},
        {std::string(INLINE_SMILES), {"Inline", false}},
    };
    BOOST_TEST((replacements_by_label == expected));

    apply_monomer_replacements(*monomer_mol, replacements);
    BOOST_TEST(to_string(*monomer_mol, Format::HELM) ==
               fmt::format("CHEM1{{[Moved2]}}|CHEM2{{[Reused2]}}|CHEM3{{[{}]}}|"
                           "CHEM4{{[Same]}}|CHEM5{{[Inline]}}|"
                           "PEPTIDE1{{[MyAla].A.[MyAla]}}$$$$V2.0",
                           *removed_smiles));
    BOOST_TEST(monomer_mol->getAtomWithIdx(2)->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(!monomer_mol->getAtomWithIdx(4)->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(!monomer_mol->getAtomWithIdx(0)->getProp<bool>(SMILES_MONOMER));
}

/**
 * Monomers that were only defined in the custom database become inline SMILES
 * monomers when the custom database is reset
 */
BOOST_AUTO_TEST_CASE(test_find_monomer_replacements_for_database_reset)
{
    ResetMonomerDatabase reset_db;
    auto& db = MonomerDatabase::instance();
    BOOST_REQUIRE(
        db.loadMonomersFromJson(NEW_CUSTOM_MONOMERS_JSON).second.empty());
    const auto monomer_mol =
        to_rdkit("CHEM1{[Inline]}|PEPTIDE1{[MyAla].A}$$$$V2.0", Format::HELM);
    const auto inline_smiles = db.getMonomerSmiles("Inline", ChainType::CHEM);
    const auto my_ala_smiles = db.getMonomerSmiles("MyAla", ChainType::PEPTIDE);
    BOOST_REQUIRE(inline_smiles.has_value());
    BOOST_REQUIRE(my_ala_smiles.has_value());

    MonomerSmilesMap definitions;
    cache_monomer_smiles(*monomer_mol, db, definitions);
    db.resetMonomerDefinitions();
    const auto replacements =
        find_monomer_replacements_for_database(*monomer_mol, db, definitions);
    // MyAla's structure is still in the core database as A
    BOOST_TEST((replacements ==
                std::vector<MonomerReplacement>{{0, *inline_smiles, true},
                                                {1, "A", false}}));
}

} // namespace sketcher
} // namespace schrodinger
