#define BOOST_TEST_MODULE test_monomer_tool_tips

#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include <boost/test/unit_test.hpp>

#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/sketcher/molviewer/amino_acid_item.h"
#include "schrodinger/sketcher/molviewer/atom_display_settings.h"
#include "schrodinger/sketcher/molviewer/bond_display_settings.h"
#include "schrodinger/sketcher/molviewer/chem_monomer_item.h"
#include "schrodinger/sketcher/molviewer/fonts.h"
#include "schrodinger/sketcher/molviewer/nucleic_acid_base_item.h"
#include "schrodinger/sketcher/molviewer/nucleic_acid_phosphate_item.h"
#include "schrodinger/sketcher/molviewer/nucleic_acid_sugar_item.h"

#include "../monomer_database_test_helpers.h"
#include "../qapplication_required_fixture.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);

using schrodinger::rdkit_extensions::ChainType;
using schrodinger::rdkit_extensions::MonomerDatabase;
using schrodinger::rdkit_extensions::MonomerInfo;

namespace schrodinger
{
namespace sketcher
{

/**
 * Custom monomers that cover each way that a monomer can lack a natural analog,
 * as well as a name that must be HTML-escaped
 */
static const std::string CUSTOM_MONOMERS_JSON = R"([
    {"symbol": "ttAla", "polymer_type": "PEPTIDE", "natural_analog": "A",
     "smiles": "CC(C)(C)[C@H](N[H:1])C(=O)[OH:2]",
     "name": "Tool tip <alanine> & co", "monomer_type": "Backbone", "author": "Test"},
    {"symbol": "ttX", "polymer_type": "PEPTIDE", "natural_analog": "X",
     "smiles": "CCCC(N[H:1])C(=O)[OH:2]", "name": "Tool tip X analog",
     "monomer_type": "Backbone", "author": "Test"},
    {"symbol": "ttN", "polymer_type": "RNA", "natural_analog": "N",
     "smiles": "CNc1ncnc2c1ncn2[H:1]", "name": "Tool tip N analog",
     "monomer_type": "Branch", "author": "Test"},
    {"symbol": "ttChem", "polymer_type": "CHEM", "natural_analog": "",
     "smiles": "OCCO[H:1]", "name": "Tool tip structure",
     "monomer_type": "Undefined", "author": "Test"}
])";

static MonomerInfo get_info(const std::string& symbol, ChainType chain_type)
{
    return MonomerDatabase::instance().getMonomerInfo(symbol, chain_type);
}

/**
 * Create a graphics item of the given type for a monomer of the given symbol
 * and chain, and return its tool tip
 */
template <typename T>
static QString get_item_tool_tip(const std::string& symbol,
                                 const std::string& chain_id,
                                 const bool is_smiles = false)
{
    Fonts fonts;
    AtomDisplaySettings atom_display_settings;
    BondDisplaySettings bond_display_settings;
    auto monomer =
        rdkit_extensions::makeMonomer(symbol, chain_id, 1, is_smiles);
    T item(monomer.get(), fonts, atom_display_settings, bond_display_settings);
    item.ensureToolTipPopulated();
    return item.toolTip();
}

/**
 * Make sure that standard monomers of the side bar buttons don't get Monomer
 * DB tool tips, but all other core monomers do, including pyrrolysine and
 * selenocysteine (which have no side bar buttons of their own)
 */
BOOST_AUTO_TEST_CASE(test_should_show_monomer_db_tool_tip_core)
{
    const std::vector<std::tuple<std::string, ChainType, bool>> cases{
        {"A", ChainType::PEPTIDE, false},
        {"G", ChainType::PEPTIDE, false},
        {"dA", ChainType::PEPTIDE, true},
        {"meG", ChainType::PEPTIDE, true},
        {"O", ChainType::PEPTIDE, true},
        {"U", ChainType::PEPTIDE, true},
        {"am", ChainType::PEPTIDE, true},
        {"ac", ChainType::PEPTIDE, true},
        // dR is D-arginine for peptides
        {"dR", ChainType::PEPTIDE, true},
        {"A", ChainType::RNA, false},
        {"U", ChainType::RNA, false},
        {"R", ChainType::RNA, false},
        // deoxyribose has its own side bar button
        {"dR", ChainType::RNA, false},
        {"P", ChainType::RNA, false},
        // not in the Monomer DB
        {"NOT_A_MONOMER", ChainType::PEPTIDE, false},
        {"NOT_A_MONOMER", ChainType::CHEM, false},
    };
    for (const auto& [symbol, chain_type, expected] : cases) {
        BOOST_TEST_CONTEXT(symbol << " " << static_cast<int>(chain_type))
        {
            BOOST_TEST(should_show_monomer_db_tool_tip(
                           get_info(symbol, chain_type)) == expected);
        }
    }
}

BOOST_AUTO_TEST_CASE(test_get_monomer_db_tool_tip_text_core)
{
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("dA", ChainType::PEPTIDE))
                   .toStdString() == "dA: D-Alanine (A analog)");
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("O", ChainType::PEPTIDE))
                   .toStdString() == "O: Pyrrolysine (K analog)");
    // a natural analog of X means there's no natural analog
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("am", ChainType::PEPTIDE))
                   .toStdString() == "am: C-Terminal Amine");
    // N is asparagine for peptides, not an unknown residue
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("dN", ChainType::PEPTIDE))
                   .toStdString() == "dN: D-Asparagine (N analog)");
}

BOOST_AUTO_TEST_CASE(test_get_monomer_db_tool_tip_text_missing_fields)
{
    MonomerInfo info{.symbol = "abc",
                     .polymer_type = "PEPTIDE",
                     .natural_analog = "A",
                     .smiles = "C"};
    BOOST_TEST(get_monomer_db_tool_tip_text(info).toStdString() ==
               "abc (A analog)");
    info.natural_analog = std::nullopt;
    BOOST_TEST(get_monomer_db_tool_tip_text(info).toStdString() == "abc");
    info.name = "";
    BOOST_TEST(get_monomer_db_tool_tip_text(info).toStdString() == "abc");
    info.name = "A name";
    BOOST_TEST(get_monomer_db_tool_tip_text(info).toStdString() ==
               "abc: A name");
}

BOOST_AUTO_TEST_CASE(test_custom_monomers)
{
    ResetMonomerDatabase reset_database;
    load_custom_monomers(CUSTOM_MONOMERS_JSON, 4);
    for (auto [symbol, chain_type] : {std::pair{"ttAla", ChainType::PEPTIDE},
                                      {"ttX", ChainType::PEPTIDE},
                                      {"ttN", ChainType::RNA},
                                      {"ttChem", ChainType::CHEM}}) {
        BOOST_TEST_CONTEXT(symbol)
        {
            BOOST_TEST(
                should_show_monomer_db_tool_tip(get_info(symbol, chain_type)));
        }
    }
    BOOST_TEST(
        get_monomer_db_tool_tip_text(get_info("ttAla", ChainType::PEPTIDE))
            .toStdString() == "ttAla: Tool tip <alanine> & co (A analog)");
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("ttX", ChainType::PEPTIDE))
                   .toStdString() == "ttX: Tool tip X analog");
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("ttN", ChainType::RNA))
                   .toStdString() == "ttN: Tool tip N analog");
    BOOST_TEST(get_monomer_db_tool_tip_text(get_info("ttChem", ChainType::CHEM))
                   .toStdString() == "ttChem: Tool tip structure");
}

/**
 * Make sure that the tool tips of the graphics items contain a structure image
 * and the escaped text when appropriate
 */
BOOST_AUTO_TEST_CASE(test_item_tool_tips)
{
    ResetMonomerDatabase reset_database;
    load_custom_monomers(CUSTOM_MONOMERS_JSON, 4);

    // standard monomers don't get tool tips
    BOOST_TEST(get_item_tool_tip<AminoAcidItem>("A", "PEPTIDE1").isEmpty());
    BOOST_TEST(get_item_tool_tip<NucleicAcidBaseItem>("A", "RNA1").isEmpty());
    BOOST_TEST(get_item_tool_tip<NucleicAcidSugarItem>("dR", "RNA1").isEmpty());
    BOOST_TEST(
        get_item_tool_tip<NucleicAcidPhosphateItem>("P", "RNA1").isEmpty());
    // nor do monomers that aren't in the Monomer DB
    BOOST_TEST(get_item_tool_tip<AminoAcidItem>("NOT_A_MONOMER", "PEPTIDE1")
                   .isEmpty());

    // SMILES monomers get only an image
    auto smiles_tool_tip = get_item_tool_tip<AminoAcidItem>("CC", "PEPTIDE1",
                                                            /* is_smiles = */
                                                            true);
    BOOST_TEST(smiles_tool_tip.startsWith("<img"));
    BOOST_TEST(!smiles_tool_tip.contains("<br>"));

    auto check_image_and_text = [](const QString& tool_tip,
                                   const QString& text) {
        BOOST_TEST(tool_tip.contains("<img"));
        BOOST_TEST(tool_tip.endsWith("<br>" + text + "</p>"));
    };
    check_image_and_text(get_item_tool_tip<AminoAcidItem>("dA", "PEPTIDE1"),
                         "dA: D-Alanine (A analog)");
    check_image_and_text(get_item_tool_tip<AminoAcidItem>("U", "PEPTIDE1"),
                         "U: Selenocysteine (C analog)");
    check_image_and_text(get_item_tool_tip<AminoAcidItem>("am", "PEPTIDE1"),
                         "am: C-Terminal Amine");
    check_image_and_text(get_item_tool_tip<AminoAcidItem>("ttAla", "PEPTIDE1"),
                         "ttAla: Tool tip &lt;alanine&gt; &amp; co (A analog)");
    check_image_and_text(get_item_tool_tip<NucleicAcidBaseItem>("ttN", "RNA1"),
                         "ttN: Tool tip N analog");
    check_image_and_text(get_item_tool_tip<ChemMonomerItem>("ttChem", "CHEM1"),
                         "ttChem: Tool tip structure");
}

} // namespace sketcher
} // namespace schrodinger
