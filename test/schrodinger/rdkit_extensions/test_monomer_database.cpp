#define BOOST_TEST_MODULE test_monomer_database

#include <algorithm>
#include <memory>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>
#include <boost/shared_ptr.hpp>

#include <rdkit/GraphMol/RWMol.h>
#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/MonomerInfo.h>
#include <rdkit/GraphMol/MolOps.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/SmilesParse/SmilesWrite.h>

#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/rdkit_extensions/atomistic_conversions.h"
#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/file_format.h"
#include "schrodinger/test/scopedenv.h"
#include "test_common.h"

using namespace schrodinger::rdkit_extensions;

BOOST_AUTO_TEST_CASE(reserved_unknown_residues)
{
    ResetMonomerDatabase reset;
    auto& db = MonomerDatabase::instance();
    constexpr std::string_view json = R"json([
        {"symbol":"X", "polymer_type":"PEPTIDE", "natural_analog":"X",
         "smiles":"CCC", "name":"placeholder X", "monomer_type":"Backbone",
         "author":"test"},
        {"symbol":"N", "polymer_type":"RNA", "natural_analog":"N",
         "smiles":"CCCC", "name":"placeholder N", "monomer_type":"Branch",
         "author":"test"},
        {"symbol":"N", "polymer_type":"CHEM", "natural_analog":"",
         "smiles":"CC", "name":"valid N", "monomer_type":"Undefined",
         "author":"test"}
    ])json";
    for (const auto replace : {true, false}) {
        const auto [success, failure] = replace
                                            ? db.loadMonomersFromJson(json)
                                            : db.insertMonomersFromJson(json);
        BOOST_REQUIRE_EQUAL(success.size(), 1u);
        BOOST_REQUIRE_EQUAL(failure.size(), 2u);
        BOOST_CHECK(failure[0].find("PEPTIDE symbol 'X' is reserved") !=
                    std::string::npos);
        BOOST_CHECK(failure[1].find("RNA symbol 'N' is reserved") !=
                    std::string::npos);
        BOOST_CHECK(!db.getMonomerSmiles("X", ChainType::PEPTIDE));
        BOOST_CHECK(!db.getMonomerSmiles("N", ChainType::RNA));
        BOOST_CHECK(db.getMonomerSmiles("N", ChainType::CHEM) == "CC");
    }

    // Check reserved symbols before replacing active or persisted definitions.
    BOOST_CHECK_THROW(
        db.loadMonomersFromSql(
            "INSERT INTO monomer_definitions (SYMBOL, POLYMER_TYPE, SMILES) "
            "VALUES (' X ', 'PEPTIDE', 'CCC');"),
        std::runtime_error);
    BOOST_CHECK(db.getMonomerSmiles("N", ChainType::CHEM) == "CC");
    db.loadMonomersFromSQLiteFile(
        LocalMonomerDbFixture::test_custom_monomer_db);
    BOOST_CHECK(db.getMonomerSmiles("N", ChainType::CHEM) == "CC");
}

BOOST_AUTO_TEST_CASE(database_change_subscriptions)
{
    auto& db = MonomerDatabase::instance();
    db.resetMonomerDefinitions();
    int notifications = 0;
    int second_notifications = 0;
    {
        auto connection = db.subscribeToChanges([&]() {
            ++notifications;
            // Readers can query the completed update from a callback.
            BOOST_CHECK_EQUAL(db.getMonomerDefinitions(false), "[]");
        });
        {
            auto second =
                db.subscribeToChanges([&]() { ++second_notifications; });
            // Insertion delegates to load when no custom database exists.
            db.insertMonomersFromJson("[]");
            BOOST_CHECK_EQUAL(notifications, 1);
            BOOST_CHECK_EQUAL(second_notifications, 1);
        }
        db.insertMonomersFromJson("[]");
        BOOST_CHECK_EQUAL(notifications, 2);
        BOOST_CHECK_EQUAL(second_notifications, 1);
        db.loadMonomersFromJson("[]");
        BOOST_CHECK_EQUAL(notifications, 3);
        db.loadMonomersFromSql("DELETE FROM monomer_definitions;");
        BOOST_CHECK_EQUAL(notifications, 4);
        db.canonicalizeSmilesFields();
        BOOST_CHECK_EQUAL(notifications, 5);
        BOOST_CHECK_THROW(db.loadMonomersFromJson("invalid JSON"),
                          std::exception);
        BOOST_CHECK_THROW(db.loadMonomersFromSql("invalid SQL"),
                          std::exception);
        BOOST_CHECK_EQUAL(notifications, 5);
        db.resetMonomerDefinitions();
        BOOST_CHECK_EQUAL(notifications, 6);
        // Resetting when there are no custom definitions is a no-op
        db.resetMonomerDefinitions();
        BOOST_CHECK_EQUAL(notifications, 6);
    }
    db.loadMonomersFromJson("[]");
    db.resetMonomerDefinitions();
    BOOST_CHECK_EQUAL(notifications, 6);
}

BOOST_DATA_TEST_CASE(Check_Core_Monomers_Are_Canonical,
                     boost::unit_test::data::make({0, 1}), ff_state)
{
    // If this test fails, then we need to update
    // monomer_db_default_monomers.h with new
    // canonical SMILES/CORE_SMILES.
    // (this should only happen if RDKit's canonicalization
    // code changes).

    // We run this with both RDKit's stereo algorithms to check that
    // the monomer DB is agnostic to the flag (we force it enabled).
    // Using ScopedFeatureFlag here won't work, since when this is
    // executed, the toplevel.py script has already set the env var,
    // so just changing the feature flag here won't have any effect. We
    // have to go for the env var directly.
    schrodinger::test::ScopedEnvVar rdk_stereo_algo_env_var(
        "RDK_USE_LEGACY_STEREO_PERCEPTION",
        std::to_string(static_cast<int>(ff_state)));

    auto& mdb = MonomerDatabase::instance();

    // Make sure we don't have custom monomers.
    mdb.resetMonomerDefinitions();

    auto current_core_monomers = mdb.getMonomerDefinitions();

    // now, recanonicalize the core monomers
    constexpr bool include_core_monomers = true;
    mdb.canonicalizeSmilesFields(include_core_monomers);

    auto canonical_core_monomers = mdb.getMonomerDefinitions();

    BOOST_CHECK_EQUAL(current_core_monomers, canonical_core_monomers);
}

BOOST_AUTO_TEST_CASE(TestExistingResidue)
{

    constexpr std::string_view ala_smiles =
        "C[C@H](N[H:1])C(=O)[OH:2] |atomProp:0.pdbName. CB :1.pdbName. CA "
        ":2.pdbName. N  :3.pdbName. H  :4.pdbName. C  :5.pdbName. O  "
        ":6.pdbName. OXT|";

    const auto& mdb = MonomerDatabase::instance();

    auto helm_info = mdb.getHelmInfo("ALA");
    BOOST_REQUIRE(helm_info.has_value());
    BOOST_CHECK_EQUAL(std::get<0>(*helm_info), "A");
    BOOST_CHECK_EQUAL(std::get<1>(*helm_info), ala_smiles);
    BOOST_CHECK(std::get<2>(*helm_info) == ChainType::PEPTIDE);

    auto smiles = mdb.getMonomerSmiles("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(smiles.has_value());
    BOOST_CHECK_EQUAL(*smiles, ala_smiles);

    auto pdb_code = mdb.getPdbCode("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(pdb_code.has_value());
    BOOST_CHECK_EQUAL(*pdb_code, "ALA");
}

BOOST_AUTO_TEST_CASE(find_monomer_by_smiles_matches_structure_and_attachments)
{
    ResetMonomerDatabase reset_db;
    auto& db = MonomerDatabase::instance();
    db.resetMonomerDefinitions();

    const auto check_alanine = [&db](const std::string& smiles) {
        const auto match = db.findMonomerBySmiles(smiles, ChainType::PEPTIDE);
        BOOST_REQUIRE(match.has_value());
        BOOST_CHECK_EQUAL(match->symbol, "A");
    };
    check_alanine("C[C@H](N[H:1])C(=O)[OH:2]");
    check_alanine("C[C@H](N[H:1])C(=O)[OH:2] |a:1|");
    BOOST_CHECK(!db.findMonomerBySmiles("C[C@H](N[H:1])C(=O)[OH:2] |o1:1|",
                                        ChainType::PEPTIDE)
                     .has_value());
    check_alanine(
        "C[C@H](N[H:1])C(=O)[OH:2] |atomProp:0.pdbName. CB  :1.pdbName. "
        "CA :2.pdbName. N  :3.pdbName. H  :4.pdbName. C  :5.pdbName. O  "
        ":6.pdbName. OXT|");
    check_alanine("[H]C([H])([H])[C@H](N[H:1])C(=O)[O:2][H]");
    check_alanine("[1*]N[C@@H](C)C(=O)[2*]");
    check_alanine("*N[C@@H](C)C(=O)* |$_R1;;;;;;_R2$|");
    check_alanine("C[C@H](N)C(=O)[2*] |$;;_R1;;;$|");

    // Unspecified caps do not constrain a match; explicit leaving groups do.
    BOOST_CHECK(!db.findMonomerBySmiles("[Cl:1]N[C@@H](C)C(=O)[OH:2]",
                                        ChainType::PEPTIDE)
                     .has_value());
    BOOST_CHECK(!db.findMonomerBySmiles("C[C@H](N[H:1])C(=O)[18OH:2]",
                                        ChainType::PEPTIDE)
                     .has_value());
    check_alanine("C[C@H](N[H:1])C(=O)[O-:2]");
    const auto opposite_enantiomer = db.findMonomerBySmiles(
        "C[C@@H](N[H:1])C(=O)[OH:2]", ChainType::PEPTIDE);
    BOOST_REQUIRE(opposite_enantiomer.has_value());
    BOOST_CHECK_EQUAL(opposite_enantiomer->symbol, "dA");
    BOOST_CHECK(
        !db.findMonomerBySmiles("[1*]N[C@@H](C)C(=O)O[2*]", ChainType::PEPTIDE)
             .has_value());
    BOOST_CHECK(!db.findMonomerBySmiles("C[C@H](N)C(=O)O |$;;_R1;;;_R2$|",
                                        ChainType::PEPTIDE)
                     .has_value());
    BOOST_CHECK(
        !db.findMonomerBySmiles("[1*]N[C@@H](C)C(=O)[3*]", ChainType::PEPTIDE)
             .has_value());
    BOOST_CHECK(
        !db.findMonomerBySmiles("[2*]N[C@@H](C)C(=O)[1*]", ChainType::PEPTIDE)
             .has_value());
    BOOST_CHECK(
        !db.findMonomerBySmiles("[1*]N[C@@H](C)C(=O)[1*]", ChainType::PEPTIDE)
             .has_value());
    BOOST_CHECK(
        !db.findMonomerBySmiles("[1*]N[C@@H](C)C(=O)[2*]", ChainType::CHEM)
             .has_value());

    const auto rna_sugar = db.getMonomerSmiles("R", ChainType::RNA);
    BOOST_REQUIRE(rna_sugar.has_value());
    const auto rna_match = db.findMonomerBySmiles(*rna_sugar, ChainType::RNA);
    BOOST_REQUIRE(rna_match.has_value());
    BOOST_CHECK_EQUAL(rna_match->symbol, "R");

    // CHEM definitions without numbered attachment points are still eligible.
    db.loadMonomersFromJson(R"json([
        {
          "symbol":"A", "polymer_type":"PEPTIDE", "natural_analog":"A",
          "smiles":"CC", "core_smiles":"CC", "name":"A override",
          "monomer_type":"Backbone", "author":"test", "pdbcode":"UNL"
        },
        {
          "symbol":"Cyclohexane", "polymer_type":"CHEM",
          "natural_analog":"", "smiles":"C1CCCCC1",
          "core_smiles":"C1CCCCC1", "name":"Cyclohexane",
          "monomer_type":"Undefined", "author":"test", "pdbcode":"UNL"
        }
    ])json");
    BOOST_CHECK(
        !db.findMonomerBySmiles("C[C@H](N[H:1])C(=O)[OH:2]", ChainType::PEPTIDE)
             .has_value());
    const auto chem_match = db.findMonomerBySmiles("C1CCCCC1", ChainType::CHEM);
    BOOST_REQUIRE(chem_match.has_value());
    BOOST_CHECK_EQUAL(chem_match->symbol, "Cyclohexane");
    db.resetMonomerDefinitions();
    check_alanine("C[C@H](N[H:1])C(=O)[OH:2]");
}

/**
 * When several monomers share a structure, findMonomerBySmiles() prefers
 * standard monomers (i.e. monomers that are their own natural analog), then
 * monomers whose symbol is in the core database, then the lexically first
 * symbol.
 */
BOOST_AUTO_TEST_CASE(find_monomer_by_smiles_prefers_standard_then_core_monomers)
{
    ResetMonomerDatabase reset_db;
    auto& db = MonomerDatabase::instance();
    db.resetMonomerDefinitions();
    const std::string alanine = "C[C@H](N[H:1])C(=O)[OH:2]";
    const std::string d_alanine = "C[C@@H](N[H:1])C(=O)[OH:2]";
    const auto find_symbol = [&db](const std::string& smiles,
                                   const ChainType chain_type) {
        const auto match = db.findMonomerBySmiles(smiles, chain_type);
        return match ? match->symbol : std::string("<none>");
    };
    const auto load = [&db](const std::string_view json) {
        BOOST_REQUIRE(db.loadMonomersFromJson(json).second.empty());
    };

    // Note that SMILES must be unique within the custom database, so equivalent
    // custom monomers below are written in different ways.

    // Custom copies of alanine and D-alanine don't replace the core monomers,
    // even though their symbols are lexically first. A custom copy that's its
    // own natural analog (0A) loses to the core standard monomer (A), and a
    // custom analog (0dA) loses to the core analog (dA).
    load(R"json([
        {
          "symbol":"1Ala", "polymer_type":"PEPTIDE", "natural_analog":"A",
          "smiles":"C[C@H](N[H:1])C(=O)[OH:2]", "name":"Custom alanine",
          "monomer_type":"Backbone", "author":"test"
        },
        {
          "symbol":"0A", "polymer_type":"PEPTIDE", "natural_analog":"0A",
          "smiles":"[1*]N[C@@H](C)C(=O)[2*]", "name":"Standard alanine",
          "monomer_type":"Backbone", "author":"test"
        },
        {
          "symbol":"0dA", "polymer_type":"PEPTIDE", "natural_analog":"A",
          "smiles":"C[C@@H](N[H:1])C(=O)[OH:2]", "name":"Custom D-alanine",
          "monomer_type":"Backbone", "author":"test"
        }
    ])json");
    BOOST_TEST(find_symbol(alanine, ChainType::PEPTIDE) == "A");
    BOOST_TEST(find_symbol(d_alanine, ChainType::PEPTIDE) == "dA");
    // findAllMonomersBySmiles() returns every match in order of preference
    std::vector<std::string> alanine_symbols;
    for (const auto& match :
         db.findAllMonomersBySmiles(alanine, ChainType::PEPTIDE)) {
        alanine_symbols.push_back(match.symbol);
    }
    BOOST_TEST(alanine_symbols == (std::vector<std::string>{"A", "0A", "1Ala"}),
               boost::test_tools::per_element());
    BOOST_TEST(
        db.findAllMonomersBySmiles("not a SMILES", ChainType::PEPTIDE).empty());

    // A standard custom monomer is preferred over a core analog
    load(R"json([
        {
          "symbol":"Zala", "polymer_type":"PEPTIDE", "natural_analog":"Zala",
          "smiles":"C[C@@H](N[H:1])C(=O)[OH:2]", "name":"Standard D-alanine",
          "monomer_type":"Backbone", "author":"test"
        }
    ])json");
    BOOST_TEST(find_symbol(d_alanine, ChainType::PEPTIDE) == "Zala");

    // A custom monomer that overrides a core monomer counts as a core monomer
    load(R"json([
        {
          "symbol":"A", "polymer_type":"PEPTIDE", "natural_analog":"A",
          "smiles":"C[C@H](N[H:1])C(=O)[OH:2]", "name":"Custom A",
          "monomer_type":"Backbone", "author":"test"
        },
        {
          "symbol":"0A", "polymer_type":"PEPTIDE", "natural_analog":"0A",
          "smiles":"[1*]N[C@@H](C)C(=O)[2*]", "name":"Standard alanine",
          "monomer_type":"Backbone", "author":"test"
        }
    ])json");
    BOOST_TEST(find_symbol(alanine, ChainType::PEPTIDE) == "A");

    // Among custom-only monomers (there are no core CHEM monomers), a standard
    // monomer is preferred over a lexically earlier analog, and otherwise the
    // lexically first symbol is used
    load(R"json([
        {
          "symbol":"Zstd", "polymer_type":"CHEM", "natural_analog":"Zstd",
          "smiles":"c1ccccc1", "name":"Standard benzene",
          "monomer_type":"Undefined", "author":"test"
        },
        {
          "symbol":"Anon", "polymer_type":"CHEM", "natural_analog":"X",
          "smiles":"[H]c1ccccc1", "name":"Benzene analog",
          "monomer_type":"Undefined", "author":"test"
        },
        {
          "symbol":"Ynon", "polymer_type":"CHEM", "natural_analog":"X",
          "smiles":"C1CCCCC1", "name":"Cyclohexane Y",
          "monomer_type":"Undefined", "author":"test"
        },
        {
          "symbol":"Xnon", "polymer_type":"CHEM", "natural_analog":"X",
          "smiles":"[H]C1CCCCC1", "name":"Cyclohexane X",
          "monomer_type":"Undefined", "author":"test"
        }
    ])json");
    BOOST_TEST(find_symbol("c1ccccc1", ChainType::CHEM) == "Zstd");
    BOOST_TEST(find_symbol("C1CCCCC1", ChainType::CHEM) == "Xnon");
}

BOOST_AUTO_TEST_CASE(TestNonExistingResidue)
{
    const auto& mdb = MonomerDatabase::instance();

    auto helm_info = mdb.getHelmInfo("DUMMY");
    BOOST_REQUIRE(helm_info.has_value() == false);

    auto smiles = mdb.getMonomerSmiles("DUMMY", ChainType::PEPTIDE);
    BOOST_REQUIRE(smiles.has_value() == false);

    auto pdb_code = mdb.getPdbCode("DUMMY", ChainType::PEPTIDE);
    BOOST_REQUIRE(pdb_code.has_value() == false);
}

BOOST_AUTO_TEST_CASE(TestMonomerInfoCacheTracksDatabaseChanges)
{
    auto& db = MonomerDatabase::instance();
    db.resetMonomerDefinitions();

    const auto core_alanine = db.getMonomerInfo("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(core_alanine.smiles.has_value());
    const auto cached_alanine = db.getMonomerInfo(" A ", ChainType::PEPTIDE);
    BOOST_REQUIRE(cached_alanine.smiles.has_value());
    BOOST_CHECK_EQUAL(*cached_alanine.smiles, *core_alanine.smiles);
    const auto cached_alanine_smiles =
        db.getMonomerSmiles(" A ", ChainType::PEPTIDE);
    BOOST_REQUIRE(cached_alanine_smiles.has_value());
    BOOST_CHECK_EQUAL(*cached_alanine_smiles, *core_alanine.smiles);

    const auto rna_adenine = db.getMonomerInfo("A", ChainType::RNA);
    BOOST_REQUIRE(rna_adenine.smiles.has_value());
    BOOST_CHECK_NE(*rna_adenine.smiles, *core_alanine.smiles);
    const auto rna_adenine_smiles = db.getMonomerSmiles("A", ChainType::RNA);
    BOOST_REQUIRE(rna_adenine_smiles.has_value());
    BOOST_CHECK_EQUAL(*rna_adenine_smiles, *rna_adenine.smiles);

    const auto missing = db.getMonomerInfo("CacheTest", ChainType::PEPTIDE);
    BOOST_CHECK(!missing.smiles.has_value());
    BOOST_CHECK(
        !db.getMonomerSmiles("CacheTest", ChainType::PEPTIDE).has_value());

    constexpr std::string_view custom_json = R"JSON([{
        "symbol": "A",
        "polymer_type": "PEPTIDE",
        "natural_analog": "A",
        "smiles": "NCC",
        "name": "Cached alanine override",
        "monomer_type": "Backbone",
        "author": "test"
    }, {
        "symbol": "CacheTest",
        "polymer_type": "PEPTIDE",
        "natural_analog": "A",
        "smiles": "NCCC",
        "name": "Cached new monomer",
        "monomer_type": "Backbone",
        "author": "test"
    }])JSON";
    const auto [succeeded, failed] = db.loadMonomersFromJson(custom_json);
    BOOST_REQUIRE_EQUAL(succeeded.size(), 2);
    BOOST_CHECK(failed.empty());

    const auto overridden = db.getMonomerInfo("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(overridden.name.has_value());
    BOOST_REQUIRE(overridden.smiles.has_value());
    BOOST_CHECK_EQUAL(*overridden.name, "Cached alanine override");
    const auto overridden_smiles = db.getMonomerSmiles("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(overridden_smiles.has_value());
    BOOST_CHECK_EQUAL(*overridden_smiles, *overridden.smiles);
    const auto added = db.getMonomerInfo("CacheTest", ChainType::PEPTIDE);
    BOOST_REQUIRE(added.name.has_value());
    BOOST_REQUIRE(added.smiles.has_value());
    BOOST_CHECK_EQUAL(*added.name, "Cached new monomer");
    const auto added_smiles =
        db.getMonomerSmiles("CacheTest", ChainType::PEPTIDE);
    BOOST_REQUIRE(added_smiles.has_value());
    BOOST_CHECK_EQUAL(*added_smiles, *added.smiles);

    db.resetMonomerDefinitions();
    const auto restored = db.getMonomerInfo("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(restored.smiles.has_value());
    BOOST_CHECK_EQUAL(*restored.smiles, *core_alanine.smiles);
    const auto restored_smiles = db.getMonomerSmiles("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(restored_smiles.has_value());
    BOOST_CHECK_EQUAL(*restored_smiles, *core_alanine.smiles);
    BOOST_CHECK(
        !db.getMonomerInfo("CacheTest", ChainType::PEPTIDE).smiles.has_value());
    BOOST_CHECK(
        !db.getMonomerSmiles("CacheTest", ChainType::PEPTIDE).has_value());
}

BOOST_AUTO_TEST_CASE(TestGetNaturalAnalog)
{
    // getNaturalAnalog() now returns std::optional, consistent with other
    // MonomerDatabase methods. This resolves the X/N ambiguity issue.
    const auto& mdb = MonomerDatabase::instance();

    auto analog = mdb.getNaturalAnalog("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(analog.has_value());
    BOOST_CHECK_EQUAL(*analog, "A");

    // Non-existent monomers return nullopt instead of "X"
    auto dummy_analog = mdb.getNaturalAnalog("DUMMY", ChainType::PEPTIDE);
    BOOST_CHECK(!dummy_analog.has_value());

    // peptide caps do not have analogs!
    auto ace_analog = mdb.getNaturalAnalog("ACE", ChainType::PEPTIDE);
    BOOST_CHECK(!ace_analog.has_value());
}

BOOST_AUTO_TEST_CASE(TestRiboseStereochemistry)
{
    // The ribose backbone monomer must be beta-D-ribofuranose; it used to
    // have the wrong configuration at the anomeric carbon (C1).
    auto smiles =
        MonomerDatabase::instance().getMonomerSmiles("R", ChainType::RNA);
    BOOST_REQUIRE(smiles.has_value());

    auto canonicalize = [](const std::string& input) {
        std::unique_ptr<RDKit::RWMol> mol(RDKit::SmilesToMol(input));
        BOOST_REQUIRE(mol);
        for (auto atom : mol->atoms()) {
            atom->setAtomMapNum(0);
        }
        RDKit::MolOps::removeHs(*mol);
        return RDKit::MolToSmiles(*mol);
    };

    // beta-D-ribofuranose (PubChem CID 447347)
    const std::string beta_d_ribofuranose =
        "C([C@@H]1[C@H]([C@H]([C@@H](O1)O)O)O)O";
    BOOST_CHECK_EQUAL(canonicalize(*smiles), canonicalize(beta_d_ribofuranose));
}

BOOST_AUTO_TEST_CASE(TestGetMonomerDbFromSql)
{
    constexpr std::string_view dummy_sql =
        ("    INSERT INTO monomer_definitions (" //
         "SYMBOL, "                              //
         "POLYMER_TYPE, "                        //
         "NATURAL_ANALOG, "                      //
         "SMILES, "                              //
         "CORE_SMILES, "                         //
         "NAME, "                                //
         "MONOMER_TYPE, "                        //
         "AUTHOR, "                              //
         "PDBCODE"                               //
         "   ) VALUES ("                         //
         "'dummy_symbol', "                      //
         "'PEPTIDE', "                           // This one needs to be real!
         "'dummy_analog1', "                     //
         "'NNNN', "                              // This needs to be parseable
         "'dummy_core_smiles1', "                //
         "'dummy_name1', "                       //
         "'dummy_monomertype1', "                //
         "'dummy_author1', "                     //
         "'dummy_pdbcode1'"                      //
         "   ), ("                               //
         "'C', "                                 // Override the core table!
         "'PEPTIDE', "                           // This one needs to be real!
         "'dummy_analog2', "                     //
         "'CCCC', "                              // This needs to be parseable
         "'dummy_core_smiles2', "                //
         "'dummy_name2', "                       //
         "'dummy_monomertype2', "                //
         "'dummy_author2', "                     //
         "'dummy_pdbcode2'"                      //
         ");");

    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.loadMonomersFromSql(dummy_sql);

    // Default monomers are available from the core_monomers table
    auto a_analog = monomer_db.getNaturalAnalog("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(a_analog.has_value());
    BOOST_CHECK_EQUAL(*a_analog, "A");

    // The "C" definition in the custom monomers table overrides/hides the
    // one from the core monomers table
    auto c_analog = monomer_db.getNaturalAnalog("C", ChainType::PEPTIDE);
    BOOST_REQUIRE(c_analog.has_value());
    BOOST_CHECK_EQUAL(*c_analog, "dummy_analog2");

    // This is the one we just added
    auto dummy_analog =
        monomer_db.getNaturalAnalog("dummy_symbol", ChainType::PEPTIDE);
    BOOST_REQUIRE(dummy_analog.has_value());
    BOOST_CHECK_EQUAL(*dummy_analog, "dummy_analog1");

    BOOST_CHECK_THROW(monomer_db.loadMonomersFromSql("not really sql"),
                      std::runtime_error);
}

BOOST_AUTO_TEST_CASE(TestGetMonomerDbFromJson)
{
    constexpr std::string_view dummy_json =
        ("[{"
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"NNNN\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"dummy_name1\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"author\": \"dummy_author1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "}, {"
         "\"symbol\": \"C\","             // Override the core table!
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog2\","
         "\"smiles\": \"CCCC\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles2\","
         "\"name\": \"dummy_name2\","
         "\"monomer_type\": \"dummy_monomertype2\","
         "\"author\": \"dummy_author2\","
         "\"pdbcode\": \"dummy_pdbcode2\""
         "}]");

    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.loadMonomersFromJson(dummy_json);

    // Default monomers are available from the core_monomers table
    auto a_analog = monomer_db.getNaturalAnalog("A", ChainType::PEPTIDE);
    BOOST_REQUIRE(a_analog.has_value());
    BOOST_CHECK_EQUAL(*a_analog, "A");

    // The "C" definition in the custom monomers table overrides/hides the
    // one from the core monomers table
    auto c_analog = monomer_db.getNaturalAnalog("C", ChainType::PEPTIDE);
    BOOST_REQUIRE(c_analog.has_value());
    BOOST_CHECK_EQUAL(*c_analog, "dummy_analog2");

    // This is the one we just added
    auto dummy_analog =
        monomer_db.getNaturalAnalog("dummy_symbol", ChainType::PEPTIDE);
    BOOST_REQUIRE(dummy_analog.has_value());
    BOOST_CHECK_EQUAL(*dummy_analog, "dummy_analog1");

    BOOST_CHECK_THROW(monomer_db.loadMonomersFromJson("not really json"),
                      std::runtime_error);
}

BOOST_DATA_TEST_CASE(TestLoadMonomersWithOptionalSmilesCanonicalization,
                     boost::unit_test::data::make({false, true}),
                     run_smiles_canonicalization)
{
    // Deliberately use noncanonical SMILES to verify that disabling
    // canonicalization preserves the supplied SMILES and CORE_SMILES.
    constexpr std::string_view json = R"JSON([{
        "symbol": "TestEthanol",
        "polymer_type": "CHEM",
        "natural_analog": "X",
        "smiles": "OCC",
        "core_smiles": "OCC",
        "name": "Test Ethanol",
        "monomer_type": "Undefined",
        "author": "test"
    }])JSON";

    auto& db = MonomerDatabase::instance();
    const auto [succeeded, failed] =
        db.loadMonomersFromJson(json, run_smiles_canonicalization);
    BOOST_REQUIRE_EQUAL(succeeded.size(), 1);
    BOOST_CHECK(failed.empty());

    const auto info = db.getMonomerInfo("TestEthanol", ChainType::CHEM);
    BOOST_REQUIRE(info.smiles.has_value());
    BOOST_REQUIRE(info.core_smiles.has_value());
    const auto expected_smiles = run_smiles_canonicalization ? "CCO" : "OCC";
    BOOST_CHECK_EQUAL(*info.smiles, expected_smiles);
    BOOST_CHECK_EQUAL(*info.core_smiles, "OCC");
    db.resetMonomerDefinitions();
}

BOOST_AUTO_TEST_CASE(TestUpdateCustomDB)
{
    constexpr std::string_view dummy_json =
        ("[{"
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"NNNN\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"dummy_name1\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"author\": \"dummy_author1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "}]");

    auto& monomer_db = MonomerDatabase::instance();
    auto res = monomer_db.loadMonomersFromJson(dummy_json);

    BOOST_REQUIRE_EQUAL(res.first.size(), 1);
    BOOST_REQUIRE_EQUAL(res.second.size(), 0);

    int notifications = 0;
    auto connection = monomer_db.subscribeToChanges([&]() { ++notifications; });
    monomer_db.loadMonomersFromSQLiteFile(
        LocalMonomerDbFixture::test_custom_monomer_db);
    BOOST_CHECK_EQUAL(notifications, 1);
}

BOOST_AUTO_TEST_CASE(TestNameEscaping)
{
    constexpr std::string_view json_for_12ddR = R"JSON(
        [{
        "symbol": "12ddR",
        "polymer_type": "RNA",
        "natural_analog": "R",
        "smiles": "[H:1]OC[C@H]1OCC[C@@H]1O[H:2]",
         "core_smiles": "OC[C@H]1OCC[C@@H]1O",
         "name": "1',2'-Di-Deoxy-Ribose",
         "monomer_type": "Backbone",
         "author": "Pistoia Alliance",
         "pdbcode": "UNK "
         }]
    )JSON";
    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.loadMonomersFromJson(json_for_12ddR);
}

BOOST_AUTO_TEST_CASE(TestSymbolLookupWithApostrophe)
{
    constexpr std::string_view json = R"JSON([{
        "symbol": "Qa'9",
        "polymer_type": "PEPTIDE",
        "natural_analog": "W",
        "smiles": "NC(C(=O)[OH:2])C1CC1",
        "name": "QAtest9",
        "monomer_type": "Backbone",
        "author": "test"
    }])JSON";

    auto& monomer_db = MonomerDatabase::instance();
    const auto [succeeded, failed] = monomer_db.loadMonomersFromJson(json);
    BOOST_REQUIRE_EQUAL(succeeded.size(), 1);
    BOOST_REQUIRE(failed.empty());

    const auto smiles = monomer_db.getMonomerSmiles("Qa'9", ChainType::PEPTIDE);
    BOOST_REQUIRE(smiles.has_value());
    BOOST_CHECK_EQUAL(*smiles, "NC(C(=O)[OH:2])C1CC1");
    monomer_db.resetMonomerDefinitions();
}

BOOST_AUTO_TEST_CASE(TestSmilesEscaping)
{
    constexpr std::string_view json_for_boc_ser_bzl = R"JSON(
        [{
        "symbol": "Boc_Ser(Bzl)",
        "polymer_type": "PEPTIDE",
        "natural_analog": "S",
        "smiles": "CC(C)(C)OC(=O)N[C@@H](COCc1ccccc1)C(=O)[OH:2] |atomProp:7.pdbName. N  :8.pdbName. CA :9.pdbName. CB :10.pdbName. OG :11.pdbName. C' :12.pdbName. C1':13.pdbName. C2':14.pdbName. C3':15.pdbName. C4':16.pdbName. C5':17.pdbName. C6':18.pdbName. C  :19.pdbName. O  |",
         "core_smiles": "CC(C)(C)OC(=O)N[C@H](C=O)COCc1ccccc1",
         "name": "N-alpha-t.-Boc-O-benzyl-L-serine",
         "monomer_type": "Backbone",
         "author": "ChEMBL",
         "pdbcode": "UNK "
         }]
    )JSON";
    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.loadMonomersFromJson(json_for_boc_ser_bzl);
    monomer_db.canonicalizeSmilesFields();
}

BOOST_AUTO_TEST_CASE(TestHistidineProtonationStates)
{
    const std::string helm_str =
        "PEPTIDE1{A."
        "[O=C([C@H](Cc1c[nH]cn1)N[*:1])[*:2]]."     // HID
        "[O=C([C@H](Cc1cnc[nH]1)N[*:1])[*:2]]."     // HIE
        "[O=C([C@H](Cc1c[nH+]c[nH]1)N[*:1])[*:2]]." // HIP
        "[O=C([C@H](Cc1cnc[nH]1)N[*:1])[*:2]]."     // HIS
        "A}$$$$V2.0";
    auto monomer_mol = to_rdkit(helm_str);

    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol != nullptr);

    auto map_resnum_to_resname = std::unordered_map<int, std::string>{
        {2, "HID"}, {3, "HIE"}, {4, "HIP"}, {5, "HIS"}};

    for (auto atom : atomistic_mol->atoms()) {
        auto res_info = dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
            atom->getMonomerInfo());
        if (res_info) {
            auto resnum = res_info->getResidueNumber();
            auto it = map_resnum_to_resname.find(resnum);
            if (it != map_resnum_to_resname.end()) {
                const_cast<RDKit::AtomPDBResidueInfo*>(res_info)
                    ->setResidueName(it->second);
            }
        }
    }

    auto new_monomer_mol = toMonomeric(*atomistic_mol, true);
    BOOST_REQUIRE(new_monomer_mol != nullptr);

    const std::string expected_helm_str = "PEPTIDE1{A.H.H.H.H.A}$$$$V2.0";
    auto helm_result = to_string(*new_monomer_mol, Format::HELM);

    BOOST_TEST(helm_result == expected_helm_str);
}

BOOST_AUTO_TEST_CASE(TestGetNonNaturalAnalogs)
{
    auto& mdb = MonomerDatabase::instance();
    mdb.resetMonomerDefinitions();

    auto analogs = mdb.getMonomersByNaturalAnalog(ChainType::PEPTIDE);

    // The core DB should contain non-natural peptide analogs
    BOOST_REQUIRE(!analogs.empty());

    // D-Alanine ("dA") should be listed under natural analog "A"
    auto it = analogs.find("A");
    BOOST_REQUIRE(it != analogs.end());
    BOOST_REQUIRE(!it->second.empty());

    bool found_dA = false;
    for (const auto& info : it->second) {
        BOOST_REQUIRE(info.symbol.has_value());
        BOOST_REQUIRE(info.natural_analog.has_value());
        // Every entry must have SYMBOL != NATURAL_ANALOG
        BOOST_CHECK_NE(*info.symbol, *info.natural_analog);
        if (*info.symbol == "dA") {
            found_dA = true;
            BOOST_CHECK_EQUAL(*info.natural_analog, "A");
        }
    }
    BOOST_CHECK(found_dA);

    // Verify that standard amino acids (SYMBOL == NATURAL_ANALOG) are excluded
    for (const auto& [natural_analog, entries] : analogs) {
        for (const auto& info : entries) {
            BOOST_CHECK_NE(info.symbol.value_or(""), natural_analog);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestDNInsertionLogs)
{
    constexpr std::string_view dummy_json =
        ("["
         "{" // Monomer 1: This should insert ok
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"NNNN\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"dummy_name1\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"author\": \"dummy_author1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "},"
         "{" // Monomer 2: Failure due to missing author
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"NNNN\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"dummy_name1\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "},"
         "{" // Monomer 3: Failure due to blank name
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"NNNN\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"author\": \"dummy_author1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "},"
         "{" // Monomer 4: Failure due to unparseable SMILES
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"not parseable\","
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"dummy_name1\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"author\": \"dummy_author1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "},"
         "{" // Monomer 5: duplicate of the 1st one; overwrites it
         "\"symbol\": \"dummy_symbol\","
         "\"polymer_type\": \"PEPTIDE\"," // This one needs to be real!
         "\"natural_analog\": \"dummy_analog1\","
         "\"smiles\": \"NNNN\"," // This needs to be parseable
         "\"core_smiles\": \"dummy_core_smiles1\","
         "\"name\": \"dummy_name1\","
         "\"monomer_type\": \"dummy_monomertype1\","
         "\"author\": \"dummy_author1\","
         "\"pdbcode\": \"dummy_pdbcode1\""
         "}"
         "]");

    auto& monomer_db = MonomerDatabase::instance();
    const auto [succeeded, failed] =
        monomer_db.loadMonomersFromJson(dummy_json);

    BOOST_REQUIRE_EQUAL(succeeded.size(), 2);
    BOOST_REQUIRE_EQUAL(failed.size(), 3);

    BOOST_CHECK_EQUAL(
        succeeded[0].find("Monomer definition 1: inserted successfully."), 0);
    BOOST_CHECK_EQUAL(
        succeeded[1].find("Monomer definition 5: inserted successfully."), 0);

    BOOST_CHECK_EQUAL(
        failed[0].find(
            "Monomer definition 2: monomer is missing required field(s)."),
        0);
    BOOST_CHECK_NE(failed[0].find("AUTHOR='(null)'"), std::string::npos);

    BOOST_CHECK_EQUAL(
        failed[1].find(
            "Monomer definition 3: monomer must have a non-empty name."),
        0);
    BOOST_CHECK_NE(failed[1].find("NAME=''"), std::string::npos);

    BOOST_CHECK_EQUAL(
        failed[2].find(
            "Monomer definition 4: Could not canonicalize monomer SMILES."),
        0);
}

BOOST_AUTO_TEST_CASE(TestMultiAtomLGCanonicalization)
{
    ResetMonomerDatabase reset_db;

    constexpr std::string_view custom_json = R"JSON([
        {
            "symbol": "TriC",
            "polymer_type": "PEPTIDE",
            "natural_analog": "X",
            "smiles": "CC[CH2:4]CC(=O)[OH:1]",
            "core_smiles": "*CC(*)=O |$_R4;;;_R1;$|",
            "rgroups": "{\"R1\":\"*O |$_R1;$|\",\"R4\":\"*CCC |$_R4;;;$|\"}",
            "name": "Propane",
            "monomer_type": "Backbone",
            "author": "Example",
            "pdbcode": "PRP"
        },
        {
            "symbol": "NoCore",
            "polymer_type": "PEPTIDE",
            "natural_analog": "X",
            "smiles": "CC[OH:1]",
            "name": "Ethanol",
            "monomer_type": "Backbone",
            "author": "Example",
            "pdbcode": "ETH"
        }
    ])JSON";

    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.loadMonomersFromJson(custom_json);

    const auto monomer_info =
        monomer_db.getMonomerInfo("TriC", ChainType::PEPTIDE);
    BOOST_REQUIRE(monomer_info.smiles.has_value());
    BOOST_CHECK_EQUAL(*monomer_info.smiles, "CC[CH2:4]CC(=O)[OH:1]");
    BOOST_REQUIRE(monomer_info.core_smiles.has_value());
    BOOST_CHECK_EQUAL(*monomer_info.core_smiles, "*CC(*)=O |$_R4;;;_R1;$|");

    const auto no_core_info =
        monomer_db.getMonomerInfo("NoCore", ChainType::PEPTIDE);
    BOOST_REQUIRE(no_core_info.smiles.has_value());
    BOOST_CHECK_EQUAL(*no_core_info.smiles, "CC[OH:1]");
    BOOST_REQUIRE(no_core_info.core_smiles.has_value());
    BOOST_CHECK_EQUAL(*no_core_info.core_smiles, "CC");
}

BOOST_AUTO_TEST_CASE(TestGetCustomAndCoreMonomers)
{
    ResetMonomerDatabase reset_db;

    // The core DB has 60 PEPTIDE backbone monomers, 2 PEPTIDE terminal
    // monomers and 8 RNA monomers
    constexpr std::size_t num_core_monomers = 70;
    constexpr std::size_t num_core_peptides = 62;

    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.resetMonomerDefinitions();
    BOOST_TEST(monomer_db.getCustomMonomers().empty());
    BOOST_TEST(monomer_db.getCoreMonomers().size() == num_core_monomers);

    // one custom monomer of each polymer type, including one that overrides
    // a core monomer
    constexpr std::string_view custom_json = R"JSON([
        {
            "symbol": "C",
            "polymer_type": "PEPTIDE",
            "natural_analog": "C",
            "smiles": "N[C@@H](CS)C(=O)O",
            "name": "Custom cysteine",
            "monomer_type": "Backbone",
            "author": "test"
        },
        {
            "symbol": "TestBase",
            "polymer_type": "RNA",
            "natural_analog": "A",
            "smiles": "Nc1ncnc2[nH]cnc12",
            "name": "Test base",
            "monomer_type": "Branch",
            "author": "test"
        },
        {
            "symbol": "TestEthanol",
            "polymer_type": "CHEM",
            "natural_analog": "X",
            "smiles": "CCO",
            "name": "Test ethanol",
            "monomer_type": "Undefined",
            "author": "test"
        }
    ])JSON";
    const auto [succeeded, failed] =
        monomer_db.loadMonomersFromJson(custom_json);
    BOOST_REQUIRE_EQUAL(succeeded.size(), 3);
    BOOST_REQUIRE(failed.empty());

    auto custom_monomers = monomer_db.getCustomMonomers();
    BOOST_REQUIRE_EQUAL(custom_monomers.size(), 3);
    std::vector<std::pair<std::string, std::string>> custom_ids;
    for (const auto& info : custom_monomers) {
        custom_ids.emplace_back(info.symbol.value_or(""),
                                info.polymer_type.value_or(""));
    }
    std::ranges::sort(custom_ids);
    std::vector<std::pair<std::string, std::string>> expected_ids{
        {"C", "PEPTIDE"}, {"TestBase", "RNA"}, {"TestEthanol", "CHEM"}};
    BOOST_TEST((custom_ids == expected_ids));
    auto custom_cys = std::ranges::find(
        custom_monomers, std::optional<std::string>("C"), &MonomerInfo::symbol);
    BOOST_REQUIRE(custom_cys != custom_monomers.end());
    BOOST_TEST(custom_cys->name.value_or("") == "Custom cysteine");

    // the core monomers are unaffected by the custom DB, including the
    // overridden core cysteine
    auto core_monomers = monomer_db.getCoreMonomers();
    BOOST_TEST(core_monomers.size() == num_core_monomers);
    auto core_cys = std::ranges::find_if(core_monomers, [](const auto& info) {
        return info.symbol == "C" && info.polymer_type == "PEPTIDE";
    });
    BOOST_REQUIRE(core_cys != core_monomers.end());
    BOOST_TEST(core_cys->name.value_or("") != "Custom cysteine");

    // the refactored per-polymer-type query still reads both DBs
    BOOST_TEST(monomer_db.getMonomersByPolymerType(ChainType::PEPTIDE).size() ==
               num_core_peptides + 1);
    BOOST_TEST(monomer_db.getMonomersByPolymerType(ChainType::CHEM).size() ==
               1);

    monomer_db.resetMonomerDefinitions();
    BOOST_TEST(monomer_db.getCustomMonomers().empty());
    BOOST_TEST(monomer_db.getCoreMonomers().size() == num_core_monomers);
}

/**
 * @return the symbols of the given monomers, sorted
 */
static std::vector<std::string>
get_sorted_symbols(const std::vector<MonomerInfo>& monomers)
{
    std::vector<std::string> symbols;
    for (const auto& info : monomers) {
        symbols.push_back(info.symbol.value_or(""));
    }
    std::ranges::sort(symbols);
    return symbols;
}

/**
 * getCoreMonomersByNaturalAnalog() only reads the core DB, so custom monomers,
 * including overrides of core monomers with a different natural analog, never
 * change its result
 */
BOOST_AUTO_TEST_CASE(TestGetCoreMonomersByNaturalAnalog)
{
    ResetMonomerDatabase reset_db;

    auto& monomer_db = MonomerDatabase::instance();
    monomer_db.resetMonomerDefinitions();
    const auto core_peptides =
        monomer_db.getCoreMonomersByNaturalAnalog(ChainType::PEPTIDE);
    const auto core_rna =
        monomer_db.getCoreMonomersByNaturalAnalog(ChainType::RNA);
    auto check_core_analogs = [&]() {
        const auto peptides =
            monomer_db.getCoreMonomersByNaturalAnalog(ChainType::PEPTIDE);
        BOOST_TEST(peptides.size() == core_peptides.size());
        BOOST_TEST(get_sorted_symbols(peptides.at("A")) ==
                       (std::vector<std::string>{"dA", "meA"}),
                   boost::test_tools::per_element());
        BOOST_TEST(get_sorted_symbols(peptides.at("G")) ==
                       (std::vector<std::string>{"meG"}),
                   boost::test_tools::per_element());
        BOOST_TEST(get_sorted_symbols(peptides.at("X")) ==
                       (std::vector<std::string>{"ac", "am"}),
                   boost::test_tools::per_element());
        BOOST_TEST(peptides.at("G").front().name.value_or("") ==
                   "Sarcosine (N-Methyl-Glycine)");
        const auto rna =
            monomer_db.getCoreMonomersByNaturalAnalog(ChainType::RNA);
        BOOST_TEST(rna.size() == core_rna.size());
        // only dR has a natural analog other than itself
        BOOST_TEST(rna.size() == 1);
        BOOST_TEST(get_sorted_symbols(rna.at("R")) ==
                       (std::vector<std::string>{"dR"}),
                   boost::test_tools::per_element());
    };
    check_core_analogs();

    // a new analog of A and an override of meG that moves it to analog A
    constexpr std::string_view custom_json = R"JSON([
        {"symbol": "testA", "polymer_type": "PEPTIDE", "natural_analog": "A",
         "smiles": "CC", "name": "Test alanine analog",
         "monomer_type": "Backbone", "author": "test"},
        {"symbol": "meG", "polymer_type": "PEPTIDE", "natural_analog": "A",
         "smiles": "CN", "name": "Custom sarcosine",
         "monomer_type": "Backbone", "author": "test"}
    ])JSON";
    const auto [succeeded, failed] =
        monomer_db.loadMonomersFromJson(custom_json);
    BOOST_REQUIRE_EQUAL(succeeded.size(), 2);
    BOOST_REQUIRE(failed.empty());
    check_core_analogs();
    // the combined query does see the custom monomers
    BOOST_TEST(get_sorted_symbols(
                   monomer_db.getMonomersByNaturalAnalog(ChainType::PEPTIDE)
                       .at("A")) ==
                   (std::vector<std::string>{"dA", "meA", "meG", "testA"}),
               boost::test_tools::per_element());
}
