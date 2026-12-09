#define BOOST_TEST_MODULE Test_Sketcher
#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include <boost/test/unit_test.hpp>

#include <QToolButton>

#include "../test_common.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/sketcher/model/sketcher_model.h"
#include "schrodinger/sketcher/rdkit/monomer_analog.h"
#include "schrodinger/sketcher/widget/monomer_tool_widget.h"
#include "schrodinger/sketcher/widget/monomer_symbol_popup.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);

namespace schrodinger
{
namespace sketcher
{

/**
 * Construct with no analogs: only the standard base button is present at ID 0,
 * so the popup is empty until it offers the Monomer Database popup, which it
 * does only if the Monomer Database popup's table has a monomer of the same
 * polymer type with the popup's natural analog
 */
BOOST_AUTO_TEST_CASE(test_standard_only)
{
    MonomerSymbolPopup popup(MonomerToolType::NUCLEIC_ACID, "C", {});
    auto packets = popup.getButtonPackets();
    BOOST_TEST(packets.size() == 1);
    BOOST_TEST(popup.getSymbolForId(0).toStdString() == "C");
    BOOST_TEST(popup.getSymbolForId(1).isEmpty());
    BOOST_TEST(popup.isEmpty());

    popup.updateFromDatabase(
        {{{MonomerDbPolymerType::PEPTIDE, "C"}, {"pC"}},
         {{MonomerDbPolymerType::NUCLEIC_ACID, "A"}, {"rA"}}});
    BOOST_TEST(popup.isEmpty());
    popup.updateFromDatabase(
        {{{MonomerDbPolymerType::NUCLEIC_ACID, "C"}, {"rC"}}});
    BOOST_TEST(!popup.isEmpty());
    popup.updateFromDatabase({});
    BOOST_TEST(popup.isEmpty());
}

/**
 * Construct with two analogs: standard at ID 0, analogs at IDs 1 and 2.
 */
BOOST_AUTO_TEST_CASE(test_with_analogs)
{
    MonomerSymbolPopup popup(MonomerToolType::NUCLEIC_ACID, "C", {"5mC", "hC"});
    auto packets = popup.getButtonPackets();
    BOOST_TEST(packets.size() == 3);
    BOOST_TEST(popup.getSymbolForId(0).toStdString() == "C");
    BOOST_TEST(popup.getSymbolForId(1).toStdString() == "5mC");
    BOOST_TEST(popup.getSymbolForId(2).toStdString() == "hC");
    BOOST_TEST(popup.getSymbolForId(99).isEmpty());
    BOOST_TEST(!popup.isEmpty());

    using rdkit_extensions::ChainType;
    using rdkit_extensions::MonomerID;
    BOOST_TEST((popup.getIdForMonomer(MonomerID{"C", ChainType::RNA}) == 0));
    BOOST_TEST((popup.getIdForMonomer(MonomerID{"hC", ChainType::RNA}) == 2));
    // the chain type must match too
    BOOST_TEST(!popup.getIdForMonomer(MonomerID{"hC", ChainType::PEPTIDE})
                    .has_value());
    BOOST_TEST(
        !popup.getIdForMonomer(MonomerID{"A", ChainType::RNA}).has_value());
}

/**
 * The Monomer Database entry is only shown if the table has a monomer with the
 * popup's natural analog that isn't one of the popup's own monomers
 */
BOOST_AUTO_TEST_CASE(test_monomer_db_entry_skips_popup_monomers)
{
    MonomerSymbolPopup popup(MonomerToolType::AMINO_ACID, "A", {"dA", "meA"});
    auto* entry = popup.findChild<QToolButton*>("analog_monomer_db_btn");
    BOOST_REQUIRE(entry != nullptr);
    const PolymerTypeAndNaturalAnalog key{MonomerDbPolymerType::PEPTIDE, "A"};

    // the table's monomers with the natural analog A are all in the popup
    popup.updateFromDatabase({{key, {"dA", "meA"}}});
    BOOST_TEST(entry->isHidden());
    // a monomer with the same symbol but a different polymer type doesn't
    // count as one of the popup's monomers, but it has a different key
    popup.updateFromDatabase(
        {{key, {"dA"}}, {{MonomerDbPolymerType::NUCLEIC_ACID, "A"}, {"rA"}}});
    BOOST_TEST(entry->isHidden());
    // a monomer that isn't in the popup shows the entry
    popup.updateFromDatabase({{key, {"dA", "meA", "testAA"}}});
    BOOST_TEST(!entry->isHidden());
    popup.updateFromDatabase({{key, {""}}});
    BOOST_TEST(!entry->isHidden());
    popup.updateFromDatabase({{key, {"dA"}}});
    BOOST_TEST(entry->isHidden());
}

/**
 * Each popup button's tooltip is the name of the monomer's effective database
 * definition, which feeds the toolbar tooltip via ModularPopup::getToolTip().
 * A monomer that isn't in the database falls back to its symbol. The tooltips
 * are set by updateFromDatabase().
 */
BOOST_AUTO_TEST_CASE(test_button_tooltips)
{
    MonomerSymbolPopup popup(MonomerToolType::NUCLEIC_ACID, "C", {"5mC"});
    popup.updateFromDatabase({});
    auto packets = popup.getButtonPackets();
    BOOST_REQUIRE(packets.size() == 2);
    BOOST_TEST(packets[0].button->toolTip().toStdString() == "Cytosine");
    BOOST_TEST(packets[1].button->toolTip().toStdString() == "5mC");
}

namespace
{
// Subclass exposes the protected popup map so we can inspect what the
// MonomerToolWidget constructor wired up for each NA button.
class MonomerToolWidgetForTest : public MonomerToolWidget
{
  public:
    using MonomerToolWidget::m_nucleic_acid_symbol_popups;
};

static std::vector<std::string>
get_analog_symbols(const MonomerSymbolPopup& popup)
{
    std::vector<std::string> symbols;
    for (const auto& packet : popup.getButtonPackets()) {
        if (packet.enum_int == 0) {
            continue; // skip the standard at id 0
        }
        symbols.push_back(popup.getSymbolForId(packet.enum_int).toStdString());
    }
    return symbols;
}

static MonomerSymbolPopup*
find_popup_for_standard(const MonomerToolWidgetForTest& widget,
                        const std::string& standard_symbol)
{
    for (const auto& [btn, popup] : widget.m_nucleic_acid_symbol_popups) {
        if (popup->getSymbolForId(0).toStdString() == standard_symbol) {
            return popup;
        }
    }
    return nullptr;
}
} // namespace

/**
 * dR has NATURAL_ANALOG=R, so the analog map has no entry under "dR". The
 * widget should pull R's analog list (and R itself) into dR's popup so it
 * mirrors R's popup, which has long shown dR.
 */
BOOST_AUTO_TEST_CASE(test_dr_popup_inherits_r_analogs)
{
    MonomerToolWidgetForTest widget;
    auto* dr_popup = find_popup_for_standard(widget, "dR");
    auto* r_popup = find_popup_for_standard(widget, "R");
    BOOST_REQUIRE(dr_popup != nullptr);
    BOOST_REQUIRE(r_popup != nullptr);

    auto dr_analogs = get_analog_symbols(*dr_popup);
    auto r_analogs = get_analog_symbols(*r_popup);

    auto contains = [](const std::vector<std::string>& v,
                       const std::string& s) {
        return std::find(v.begin(), v.end(), s) != v.end();
    };
    // R appears as a clickable analog in dR's popup (the parent of dR).
    BOOST_TEST(contains(dr_analogs, "R"));
    // dR is the standard at id 0, not duplicated as an analog of itself.
    BOOST_TEST(!contains(dr_analogs, "dR"));
    // R's popup still shows dR (existing symmetric behavior).
    BOOST_TEST(contains(r_analogs, "dR"));
}

/**
 * get_analogs_for_button() lists the monomers keyed by the button's natural
 * analog, excluding the button's own symbol. The nucleic acid dR button uses
 * R's monomers, with R first, but that never applies to peptides, where dR is
 * D-arginine.
 */
BOOST_AUTO_TEST_CASE(test_get_analogs_for_button)
{
    using rdkit_extensions::ChainType;
    auto make_analogs = [](std::vector<std::string> symbols) {
        std::vector<rdkit_extensions::MonomerInfo> analogs;
        for (auto& symbol : symbols) {
            rdkit_extensions::MonomerInfo info;
            info.symbol = std::move(symbol);
            analogs.push_back(std::move(info));
        }
        return analogs;
    };
    const AnalogMap analogs_by_natural_analog{
        {"R", make_analogs({"dR", "mR"})},
        {"C", make_analogs({"dC", "aC"})},
    };

    BOOST_TEST(get_natural_analog_for_button("dR", ChainType::RNA) == "R");
    BOOST_TEST(get_natural_analog_for_button("dR", ChainType::PEPTIDE) == "dR");
    BOOST_TEST(get_natural_analog_for_button("C", ChainType::PEPTIDE) == "C");
    BOOST_TEST(get_natural_analog_for_button("R", ChainType::RNA) == "R");

    using Symbols = std::vector<std::string>;
    BOOST_TEST(get_analogs_for_button("C", ChainType::PEPTIDE,
                                      analogs_by_natural_analog) ==
                   Symbols({"dC", "aC"}),
               boost::test_tools::per_element());
    BOOST_TEST(get_analogs_for_button("R", ChainType::RNA,
                                      analogs_by_natural_analog) ==
                   Symbols({"dR", "mR"}),
               boost::test_tools::per_element());
    BOOST_TEST(get_analogs_for_button("dR", ChainType::RNA,
                                      analogs_by_natural_analog) ==
                   Symbols({"R", "mR"}),
               boost::test_tools::per_element());
    BOOST_TEST(get_analogs_for_button("dR", ChainType::PEPTIDE,
                                      analogs_by_natural_analog)
                   .empty());
}

} // namespace sketcher
} // namespace schrodinger
