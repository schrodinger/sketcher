#define BOOST_TEST_MODULE test_monomer_tool_widget
#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include <map>
#include <string>
#include <utility>
#include <vector>

#include <QAbstractButton>
#include <QAction>
#include <QButtonGroup>
#include <QEnterEvent>
#include <QGridLayout>
#include <QGraphicsSceneMouseEvent>
#include <QLineEdit>
#include <QMenu>
#include <QPointer>
#include <QProxyStyle>
#include <QSignalSpy>
#include <QStackedWidget>
#include <QStyleOptionToolButton>
#include <QTest>
#include <QTimer>

#include "../custom_monomer_test_helpers.h"
#include "../monomer_database_test_helpers.h"
#include "../test_common.h"
#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/sketcher/model/monomer_database_filter.h"
#include "schrodinger/sketcher/model/sketcher_model.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"
#include "schrodinger/sketcher/sketcher_css_style.h"
#include "schrodinger/sketcher/dialog/custom_monomer_dialog.h"
#include "schrodinger/sketcher/widget/custom_monomer_button.h"
#include "schrodinger/sketcher/widget/menu_arrow_tool_button.h"
#include "schrodinger/sketcher/widget/modular_tool_button.h"
#include "schrodinger/sketcher/widget/monomer_database_last_used_button.h"
#include "schrodinger/sketcher/widget/monomer_database_popup.h"
#include "schrodinger/sketcher/widget/monomer_symbol_popup.h"
#include "schrodinger/sketcher/widget/monomer_tool_widget.h"
#include "schrodinger/sketcher/widget/tool_button_with_popup.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);

namespace schrodinger
{
namespace rdkit_extensions
{
MAKE_ENUM_LOGGABLE(ChainType);
}

namespace sketcher
{

using rdkit_extensions::ChainType;
namespace bdata = boost::unit_test::data;

/**
 * The names of the buttons with long-press monomer popups
 */
static const std::vector<const char*> AMINO_ACID_POPUP_BUTTONS = {
    "ala_btn", "arg_btn", "asn_btn", "asp_btn", "cys_btn", "gln_btn", "glu_btn",
    "gly_btn", "his_btn", "ile_btn", "leu_btn", "lys_btn", "met_btn", "phe_btn",
    "pro_btn", "ser_btn", "thr_btn", "trp_btn", "tyr_btn", "val_btn"};
static const std::vector<const char*> NUCLEIC_ACID_POPUP_BUTTONS = {
    "na_a_btn", "na_c_btn", "na_g_btn",  "na_u_btn",
    "na_t_btn", "na_r_btn", "na_dr_btn", "na_p_btn"};

/**
 * @return All buttons with long-press monomer popups
 */
static std::vector<const char*> get_popup_button_names()
{
    auto names = AMINO_ACID_POPUP_BUTTONS;
    names.insert(names.end(), NUCLEIC_ACID_POPUP_BUTTONS.begin(),
                 NUCLEIC_ACID_POPUP_BUTTONS.end());
    return names;
}

static ModularToolButton* get_monomer_button(QWidget& widget,
                                             const std::string& name)
{
    auto* button =
        widget.findChild<ModularToolButton*>(QString::fromStdString(name));
    BOOST_REQUIRE_MESSAGE(button != nullptr, name);
    return button;
}

static MonomerSymbolPopup* get_symbol_popup(ModularToolButton* button)
{
    auto* popup = dynamic_cast<MonomerSymbolPopup*>(button->getPopupWidget());
    BOOST_REQUIRE_MESSAGE(popup != nullptr, button->objectName().toStdString());
    return popup;
}

static MonomerSymbolPopup* get_symbol_popup(QWidget& widget,
                                            const std::string& button_name)
{
    return get_symbol_popup(get_monomer_button(widget, button_name));
}

/**
 * @return The popup's monomer symbols in ID order
 */
static std::vector<std::string>
get_popup_symbols(const MonomerSymbolPopup& popup)
{
    std::vector<std::string> symbols;
    for (int id = 0; !popup.getSymbolForId(id).isEmpty(); ++id) {
        symbols.push_back(popup.getSymbolForId(id).toStdString());
    }
    return symbols;
}

/**
 * @return The popup's Monomer Database entry
 */
static QToolButton* get_monomer_db_entry(MonomerSymbolPopup& popup)
{
    auto* entry = popup.findChild<QToolButton*>("analog_monomer_db_btn");
    BOOST_REQUIRE(entry != nullptr);
    return entry;
}

/**
 * @return The names of the buttons whose popups show the Monomer Database entry
 */
static std::vector<std::string>
get_buttons_with_monomer_db_entry(QWidget& widget)
{
    std::vector<std::string> names;
    for (const auto* name : get_popup_button_names()) {
        if (!get_monomer_db_entry(*get_symbol_popup(widget, name))
                 ->isHidden()) {
            names.push_back(name);
        }
    }
    return names;
}

/**
 * @return The names of the buttons that have popups enabled
 */
static std::vector<std::string> get_buttons_with_popup(QWidget& widget)
{
    std::vector<std::string> names;
    for (const auto* name : get_popup_button_names()) {
        if (get_monomer_button(widget, name)->isPopupEnabled()) {
            names.push_back(name);
        }
    }
    return names;
}

/**
 * @return Whether the button is styled to show a popup indicator. (Note that
 * the popup indicator's style sheet is only applied while the button may show
 * the indicator, either always or on hover.)
 */
static bool is_styled_with_popup_indicator(const ToolButtonWithPopup& button)
{
    return button.styleSheet().contains("menu-indicator");
}

/**
 * With only the core database, each popup lists the button's standard monomer
 * followed by the core monomers with that natural analog, in database order,
 * and no popup has a Monomer Database entry. Buttons whose popups would be
 * empty behave like buttons without popups.
 */
BOOST_AUTO_TEST_CASE(core_monomer_popups)
{
    ResetMonomerDatabase reset_database;
    rdkit_extensions::MonomerDatabase::instance().resetMonomerDefinitions();
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();

    const std::vector<std::pair<std::string, std::vector<std::string>>>
        expected_symbols = {
            {"ala_btn", {"A", "dA", "meA"}},
            {"cys_btn", {"C", "U", "dC", "meC"}},
            {"gly_btn", {"G", "meG"}},
            {"pro_btn", {"P", "dP"}},
            {"na_a_btn", {"A"}},
            {"na_p_btn", {"P"}},
            {"na_r_btn", {"R", "dR"}},
            {"na_dr_btn", {"dR", "R"}},
        };
    for (const auto& [name, symbols] : expected_symbols) {
        BOOST_TEST_CONTEXT(name)
        {
            BOOST_TEST(get_popup_symbols(*get_symbol_popup(widget, name)) ==
                           symbols,
                       boost::test_tools::per_element());
        }
    }
    BOOST_TEST(get_buttons_with_monomer_db_entry(widget).empty());

    // every amino acid button has core analogs. Each nucleic acid base and the
    // phosphate is its own only analog, but the sugars list each other.
    auto expected_popup_buttons = std::vector<std::string>(
        AMINO_ACID_POPUP_BUTTONS.begin(), AMINO_ACID_POPUP_BUTTONS.end());
    expected_popup_buttons.insert(expected_popup_buttons.end(),
                                  {"na_r_btn", "na_dr_btn"});
    BOOST_TEST(get_buttons_with_popup(widget) == expected_popup_buttons,
               boost::test_tools::per_element());
    // the unknown monomer buttons have no popups at all
    for (const auto* name : {"unk_btn", "na_n_btn"}) {
        BOOST_TEST(widget.findChild<ToolButtonWithPopup*>(name) == nullptr);
    }

    // a button without a popup gets no popup indicator, and pressing and
    // holding it, or clicking it while it's checked, shows nothing
    widget.findChild<QAbstractButton*>("nucleic_monomer_btn")->click();
    QApplication::processEvents();
    for (const auto* name : {"na_a_btn", "ala_btn"}) {
        const bool has_popup = std::string(name) == "ala_btn";
        if (has_popup) {
            widget.findChild<QAbstractButton*>("amino_monomer_btn")->click();
            QApplication::processEvents();
        }
        BOOST_TEST_CONTEXT(name)
        {
            auto* button = get_monomer_button(widget, name);
            auto* popup = get_symbol_popup(button);
            BOOST_TEST(button->isVisible());
            BOOST_TEST(button->toolTip().contains("press & hold") == has_popup);
            // the button is styled for the indicator on hover only if it has
            // a popup
            BOOST_TEST(is_styled_with_popup_indicator(*button) == has_popup);
            // make sure that the button isn't checked, so that clicking it
            // only checks it
            get_monomer_button(widget, has_popup ? "gly_btn" : "na_c_btn")
                ->click();
            BOOST_REQUIRE(!button->isChecked());
            button->click();
            BOOST_TEST(button->isChecked());
            BOOST_TEST(!popup->isVisible());
            // the checked button only shows the indicator if it has a popup
            BOOST_TEST(is_styled_with_popup_indicator(*button) == has_popup);

            QTest::mousePress(button, Qt::LeftButton);
            QTest::qWait(400);
            BOOST_TEST(popup->isVisible() == has_popup);
            QTest::mouseRelease(button, Qt::LeftButton);
            popup->hide();
            BOOST_TEST(button->isChecked());
            button->click();
            BOOST_TEST(popup->isVisible() == has_popup);
            popup->hide();
        }
    }
}

/**
 * The Monomer Database entry sits in its own row after the monomers. It shows
 * the Monomer Database icon with the popup's standard symbol, and it isn't a
 * selectable monomer.
 */
BOOST_AUTO_TEST_CASE(monomer_db_entry_layout)
{
    MonomerToolWidget widget;
    auto icon_image = [&widget](const char* name) {
        auto* entry = get_monomer_db_entry(*get_symbol_popup(widget, name));
        return entry->icon().pixmap(entry->iconSize()).toImage();
    };
    for (const auto* name : {"cys_btn", "gly_btn", "na_r_btn", "na_dr_btn"}) {
        BOOST_TEST_CONTEXT(name)
        {
            auto* popup = get_symbol_popup(widget, name);
            auto* entry = get_monomer_db_entry(*popup);
            BOOST_TEST(entry->group() == nullptr);
            BOOST_TEST(!entry->isCheckable());
            BOOST_TEST(!entry->icon().isNull());
            const auto num_monomers = get_popup_symbols(*popup).size();
            BOOST_TEST(popup->getButtonIDs().size() == num_monomers);
            auto* grid = qobject_cast<QGridLayout*>(popup->layout());
            BOOST_REQUIRE(grid != nullptr);
            int row, column, row_span, column_span;
            grid->getItemPosition(grid->indexOf(entry), &row, &column,
                                  &row_span, &column_span);
            BOOST_TEST(row == static_cast<int>(num_monomers + 3) / 4);
            BOOST_TEST(column == 0);
        }
    }
    // the entry is labeled with the popup's standard symbol
    BOOST_TEST((icon_image("cys_btn") != icon_image("gly_btn")));
    BOOST_TEST((icon_image("na_r_btn") != icon_image("na_dr_btn")));
    // the tooltip doesn't mention the polymer type, since it's clear from the
    // popup
    BOOST_TEST(
        get_monomer_db_entry(*get_symbol_popup(widget, "cys_btn"))->toolTip() ==
        "Monomer database: Cys analogs");
    BOOST_TEST(get_monomer_db_entry(*get_symbol_popup(widget, "na_dr_btn"))
                   ->toolTip() == "Monomer database: R analogs");

    // dR's monomers have the natural analog R
    BOOST_CHECK(
        get_symbol_popup(widget, "na_dr_btn")->getMonomerDatabaseFilter() ==
        make_natural_analog_filter(MonomerDbPolymerType::NUCLEIC_ACID,
                                   NaturalAnalogFilter::SPECIFIC, "R"));
    BOOST_CHECK(
        get_symbol_popup(widget, "ala_btn")->getMonomerDatabaseFilter() ==
        make_natural_analog_filter(MonomerDbPolymerType::PEPTIDE,
                                   NaturalAnalogFilter::SPECIFIC, "A"));
}

/**
 * Custom monomers for the popup refresh tests: a peptide and an RNA monomer
 * with the natural analog A, and a custom override of the core monomer meG
 * that claims the natural analog A
 */
static const char* const POPUP_TEST_MONOMERS_JSON = R"([
    {"symbol":"testAA","polymer_type":"PEPTIDE","natural_analog":"A",
     "smiles":"CC","name":"Test amino acid","monomer_type":"backbone",
     "author":"test","pdbcode":"TAA"},
    {"symbol":"testNA","polymer_type":"RNA","natural_analog":"A",
     "smiles":"CCC","name":"Test nucleic acid","monomer_type":"branch",
     "author":"test","pdbcode":"TNA"},
    {"symbol":"meG","polymer_type":"PEPTIDE","natural_analog":"A",
     "smiles":"CN","name":"Custom sarcosine","monomer_type":"backbone",
     "author":"test"}
])";
static constexpr std::size_t NUM_POPUP_TEST_MONOMERS = 3;

/**
 * Loading or resetting a custom database never changes the popups' monomers or
 * replaces the popups. It only changes which popups have a Monomer Database
 * entry, and so which buttons have popups.
 */
BOOST_AUTO_TEST_CASE(refresh_monomer_popups)
{
    auto& db = rdkit_extensions::MonomerDatabase::instance();
    ResetMonomerDatabase reset_database;
    db.resetMonomerDefinitions();
    auto scene = TestScene::getScene();
    MonomerToolWidget widget;
    widget.setModel(scene->m_sketcher_model);
    auto second_widget = std::make_unique<MonomerToolWidget>();

    std::map<std::string, std::pair<QWidget*, std::vector<std::string>>>
        original;
    for (const auto* name : get_popup_button_names()) {
        auto* popup = get_symbol_popup(widget, name);
        original[name] = {popup, get_popup_symbols(*popup)};
    }
    auto check_popups_unchanged = [&]() {
        for (const auto& [name, popup_and_symbols] : original) {
            BOOST_TEST_CONTEXT(name)
            {
                auto* popup = get_symbol_popup(widget, name);
                BOOST_TEST(popup == popup_and_symbols.first);
                BOOST_TEST(get_popup_symbols(*popup) ==
                               popup_and_symbols.second,
                           boost::test_tools::per_element());
            }
        }
        // custom monomers never get their own popup buttons
        for (const auto* name : {"analog_testAA_btn", "na_analog_testNA_btn"}) {
            BOOST_TEST(widget.findChild<QAbstractButton*>(name) == nullptr);
        }
    };

    load_custom_monomers(POPUP_TEST_MONOMERS_JSON, NUM_POPUP_TEST_MONOMERS);
    check_popups_unchanged();
    // Ala gets a Monomer Database entry from testAA, and from the overridden
    // meG, which claims the natural analog A but isn't in Ala's popup. The core
    // analogs dA and meA alone wouldn't give it an entry, since they're already
    // in its popup. testNA gives the adenine button a popup with its standard
    // monomer and the entry.
    const std::vector<std::string> expected_entries = {"ala_btn", "na_a_btn"};
    BOOST_TEST(get_buttons_with_monomer_db_entry(widget) == expected_entries,
               boost::test_tools::per_element());
    BOOST_TEST(get_monomer_button(widget, "na_a_btn")->isPopupEnabled());
    BOOST_TEST(!get_monomer_button(widget, "na_c_btn")->isPopupEnabled());
    // popups are still associated with the model
    BOOST_TEST(get_symbol_popup(widget, "na_a_btn")->getModel() ==
               scene->m_sketcher_model);
    // widgets constructed after a load also see the current database
    {
        MonomerToolWidget late_widget;
        BOOST_TEST(get_buttons_with_monomer_db_entry(late_widget) ==
                       expected_entries,
                   boost::test_tools::per_element());
        BOOST_TEST(
            get_monomer_button(late_widget, "na_a_btn")->isPopupEnabled());
    }
    // subsequent updates must be safe after a subscriber is destroyed
    second_widget.reset();

    db.resetMonomerDefinitions();
    check_popups_unchanged();
    BOOST_TEST(get_buttons_with_monomer_db_entry(widget).empty());
    BOOST_TEST(!get_monomer_button(widget, "na_a_btn")->isPopupEnabled());
    BOOST_TEST(get_monomer_button(widget, "ala_btn")->isPopupEnabled());
    // repeated refreshes are harmless
    db.resetMonomerDefinitions();

    // insertion into an existing database also refreshes the popups, and a
    // failed load leaves them alone
    db.loadMonomersFromJson("[]");
    db.insertMonomersFromJson(POPUP_TEST_MONOMERS_JSON);
    BOOST_TEST(get_buttons_with_monomer_db_entry(widget) == expected_entries,
               boost::test_tools::per_element());
    BOOST_CHECK_THROW(db.loadMonomersFromJson("invalid JSON"), std::exception);
    BOOST_TEST(get_buttons_with_monomer_db_entry(widget) == expected_entries,
               boost::test_tools::per_element());
    check_popups_unchanged();
}

/**
 * A custom monomer only gives a popup a Monomer Database entry if it matches
 * the popup's polymer type as well as its natural analog. The R and dR popups
 * share the natural analog R, so they always agree.
 */
BOOST_AUTO_TEST_CASE(monomer_db_entry_polymer_type)
{
    ResetMonomerDatabase reset_database;
    MonomerToolWidget widget;
    load_custom_monomers(R"([
        {"symbol":"rnaA","polymer_type":"RNA","natural_analog":"A",
         "smiles":"CC","name":"Adenine analog","monomer_type":"branch",
         "author":"test"},
        {"symbol":"sugar","polymer_type":"RNA","natural_analog":"R",
         "smiles":"CCC","name":"Sugar","monomer_type":"backbone",
         "author":"test"},
        {"symbol":"chemA","polymer_type":"CHEM","natural_analog":"A",
         "smiles":"CN","name":"Structure","monomer_type":"undefined",
         "author":"test"}
    ])",
                         3);
    BOOST_TEST(
        get_buttons_with_monomer_db_entry(widget) ==
            (std::vector<std::string>{"na_a_btn", "na_r_btn", "na_dr_btn"}),
        boost::test_tools::per_element());
}

/**
 * A custom override of a core monomer changes the displayed metadata of its
 * popup entry, and of the popup's button while that entry is active, without
 * changing the entry's position, the button's monomer, the tool or the canvas.
 * Overriding the monomer's natural analog doesn't move it to another popup.
 * Drawing the entry uses the custom definition, and removing the override
 * restores the core metadata.
 */
BOOST_AUTO_TEST_CASE(custom_override_metadata)
{
    using rdkit_extensions::MonomerDatabase;
    ResetMonomerDatabase reset_database;
    MonomerDatabase::instance().resetMonomerDefinitions();
    auto scene = TestScene::getScene();
    auto* model = scene->m_sketcher_model;
    model->setValue(ModelKey::TOOL_SET, ToolSet::MONOMERIC);
    MonomerToolWidget widget;
    widget.setModel(model);
    widget.show();
    auto* gly_button = get_monomer_button(widget, "gly_btn");
    auto* gly_popup = get_symbol_popup(gly_button);
    auto* me_g_entry = gly_popup->findChild<QAbstractButton*>("analog_meG_btn");
    BOOST_REQUIRE(me_g_entry != nullptr);
    const QString core_name = "Sarcosine (N-Methyl-Glycine)";
    BOOST_TEST(me_g_entry->toolTip() == core_name);
    BOOST_TEST(get_symbol_popup(widget, "ala_btn")
                   ->findChild<QAbstractButton*>("analog_A_btn")
                   ->toolTip() == "Alanine");

    // choose meG from the popup
    gly_popup->show();
    me_g_entry->click();
    BOOST_TEST(!gly_popup->isVisible());
    BOOST_TEST(gly_button->isChecked());
    BOOST_TEST(gly_button->text() == "meG");
    BOOST_TEST(gly_button->toolTip().startsWith(core_name));
    BOOST_TEST(model->getValueString(ModelKey::AMINO_ACID_SYMBOL) == "meG");
    const auto enum_item = gly_button->getEnumItem();
    const auto ala_popup_symbols =
        get_popup_symbols(*get_symbol_popup(widget, "ala_btn"));

    QSignalSpy pinged(model, &SketcherModel::valuePinged);
    load_custom_monomers(POPUP_TEST_MONOMERS_JSON, NUM_POPUP_TEST_MONOMERS);
    BOOST_TEST(me_g_entry->toolTip() == "Custom sarcosine");
    BOOST_TEST(gly_button->toolTip().startsWith("Custom sarcosine"));
    BOOST_TEST(gly_button->toolTip().contains("press & hold"));
    BOOST_TEST(gly_button->getEnumItem() == enum_item);
    BOOST_TEST(gly_button->text() == "meG");
    BOOST_TEST(gly_button->isChecked());
    // the custom meG claims the natural analog A, but it stays in the G popup
    // and doesn't join the A popup
    BOOST_TEST(get_popup_symbols(*gly_popup) ==
                   (std::vector<std::string>{"G", "meG"}),
               boost::test_tools::per_element());
    BOOST_TEST(get_popup_symbols(*get_symbol_popup(widget, "ala_btn")) ==
                   ala_popup_symbols,
               boost::test_tools::per_element());
    // the refresh doesn't touch the model
    BOOST_TEST(pinged.empty());
    BOOST_CHECK(model->getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(model->getValueString(ModelKey::AMINO_ACID_SYMBOL) == "meG");

    // drawing uses the custom definition
    QGraphicsSceneMouseEvent press(QEvent::GraphicsSceneMousePress);
    QGraphicsSceneMouseEvent release(QEvent::GraphicsSceneMouseRelease);
    for (auto* event : {&press, &release}) {
        event->setScenePos(QPointF(0, 0));
        event->setButton(Qt::LeftButton);
        event->setButtons(Qt::LeftButton);
    }
    const auto old_count = scene->m_mol_model->getMol()->getNumAtoms();
    scene->mousePressEvent(&press);
    scene->mouseReleaseEvent(&release);
    const auto* mol = scene->m_mol_model->getMol();
    BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), old_count + 1);
    const auto* atom = mol->getAtomWithIdx(old_count);
    BOOST_TEST(get_monomer_res_name(atom) == "meG");
    BOOST_TEST(MonomerDatabase::instance()
                   .getMonomerInfo("meG", ChainType::PEPTIDE)
                   .name.value_or("") == "Custom sarcosine");

    // removing the override restores the core metadata
    MonomerDatabase::instance().resetMonomerDefinitions();
    BOOST_TEST(me_g_entry->toolTip() == core_name);
    BOOST_TEST(gly_button->toolTip().startsWith(core_name));
    BOOST_TEST(gly_button->getEnumItem() == enum_item);
}

/**
 * Popups show the effective metadata from the start when a custom database is
 * loaded before the widget is created
 */
BOOST_AUTO_TEST_CASE(custom_override_metadata_at_construction)
{
    ResetMonomerDatabase reset_database;
    load_custom_monomers(POPUP_TEST_MONOMERS_JSON, NUM_POPUP_TEST_MONOMERS);
    MonomerToolWidget widget;
    auto* gly_popup = get_symbol_popup(widget, "gly_btn");
    auto* me_g_entry = gly_popup->findChild<QAbstractButton*>("analog_meG_btn");
    BOOST_REQUIRE(me_g_entry != nullptr);
    BOOST_TEST(me_g_entry->toolTip() == "Custom sarcosine");
    rdkit_extensions::MonomerDatabase::instance().resetMonomerDefinitions();
    BOOST_TEST(me_g_entry->toolTip() == "Sarcosine (N-Methyl-Glycine)");
}

/**
 * A database change that hides the Monomer Database entry of an open popup
 * leaves the popup open without it, but one that leaves the popup empty hides
 * the popup
 */
BOOST_AUTO_TEST_CASE(database_change_with_open_popup)
{
    ResetMonomerDatabase reset_database;
    load_custom_monomers(POPUP_TEST_MONOMERS_JSON, NUM_POPUP_TEST_MONOMERS);
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();

    auto* ala_popup = get_symbol_popup(widget, "ala_btn");
    ala_popup->show();
    QApplication::processEvents();
    const auto height_with_entry = ala_popup->height();
    rdkit_extensions::MonomerDatabase::instance().resetMonomerDefinitions();
    BOOST_TEST(ala_popup->isVisible());
    BOOST_TEST(get_monomer_db_entry(*ala_popup)->isHidden());
    BOOST_TEST(ala_popup->height() < height_with_entry);
    ala_popup->hide();

    load_custom_monomers(POPUP_TEST_MONOMERS_JSON, NUM_POPUP_TEST_MONOMERS);
    auto* adenine_button = get_monomer_button(widget, "na_a_btn");
    auto* adenine_popup = get_symbol_popup(adenine_button);
    BOOST_REQUIRE(adenine_button->isPopupEnabled());
    adenine_popup->show();
    rdkit_extensions::MonomerDatabase::instance().resetMonomerDefinitions();
    BOOST_TEST(!adenine_popup->isVisible());
    BOOST_TEST(!adenine_button->isPopupEnabled());
    // the popup comes back with the entry
    load_custom_monomers(POPUP_TEST_MONOMERS_JSON, NUM_POPUP_TEST_MONOMERS);
    BOOST_TEST(adenine_button->isPopupEnabled());
    BOOST_TEST(get_symbol_popup(adenine_button) == adenine_popup);
}

/**
 * Clicking a popup's Monomer Database entry closes the popup and opens the
 * Monomer Database popup next to the side bar's Monomer Database button,
 * filtered to the popup's polymer type and natural analog, with an empty
 * search. It doesn't change the tool.
 */
BOOST_AUTO_TEST_CASE(monomer_db_entry_opens_monomer_db_popup)
{
    ResetMonomerDatabase reset_database;
    load_custom_monomers(R"([
        {"symbol":"testAA","polymer_type":"PEPTIDE","natural_analog":"A",
         "smiles":"CC","name":"Test amino acid","monomer_type":"backbone",
         "author":"test"},
        {"symbol":"sugar","polymer_type":"RNA","natural_analog":"R",
         "smiles":"CCC","name":"Sugar","monomer_type":"backbone",
         "author":"test"}
    ])",
                         2);
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    // open the Monomer Database popup normally to leave a search behind
    auto* db_popup = open_monomer_db_popup(widget);
    auto* search_box = db_popup->findChild<QLineEdit*>("monomer_db_search_le");
    BOOST_REQUIRE(search_box != nullptr);
    QTest::keyClicks(search_box, "zzz");
    db_popup->hide();
    const auto draw_tool = model.getDrawTool();

    struct Case {
        const char* button_name;
        MonomerDbPolymerType polymer_type;
        std::string analog;
        std::vector<std::string> symbols;
    };
    // the table also lists the alanine button's core analogs
    for (const auto& [button_name, polymer_type, analog, symbols] :
         {Case{"ala_btn",
               MonomerDbPolymerType::PEPTIDE,
               "A",
               {"dA", "meA", "testAA"}},
          Case{"na_dr_btn",
               MonomerDbPolymerType::NUCLEIC_ACID,
               "R",
               {"sugar"}}}) {
        BOOST_TEST_CONTEXT(button_name)
        {
            auto* popup = get_symbol_popup(widget, button_name);
            popup->show();
            get_monomer_db_entry(*popup)->click();
            BOOST_TEST(!popup->isVisible());
            BOOST_TEST(db_popup->isVisible());
            BOOST_TEST(is_next_to_monomer_db_button(widget, *db_popup));
            BOOST_CHECK(
                db_popup->getFilter() ==
                make_natural_analog_filter(
                    polymer_type, NaturalAnalogFilter::SPECIFIC, analog));
            BOOST_TEST(search_box->text().isEmpty());
            BOOST_TEST(get_monomer_db_symbols(
                           *get_monomer_db_table(*db_popup)) == symbols,
                       boost::test_tools::per_element());
            BOOST_CHECK(model.getDrawTool() == draw_tool);
            db_popup->hide();
        }
    }
}

/**
 * Clicking opens the custom monomer menu asynchronously without opening a
 * drawing dialog or changing the button's check state. Holding has no special
 * behavior.
 */
BOOST_AUTO_TEST_CASE(custom_monomer_menu_click)
{
    auto scene = TestScene::getScene();
    for (bool checked : {false, true}) {
        MonomerToolWidget widget;
        widget.setModel(scene->m_sketcher_model);
        widget.show();
        auto* button =
            widget.findChild<CustomMonomerButton*>("custom_monomer_btn");
        BOOST_REQUIRE(button != nullptr);
        auto* menu = button->findChild<QMenu*>();
        BOOST_REQUIRE(menu != nullptr);
        // Installing this as a built-in menu would reintroduce QMenu::exec().
        BOOST_TEST(button->menu() == nullptr);
        button->setChecked(checked);
        QSignalSpy clicked(button, &QToolButton::clicked);
        const auto draw_tool = scene->m_sketcher_model->getDrawTool();

        QTest::mousePress(button, Qt::LeftButton);
        QTest::qWait(300);
        BOOST_TEST(!menu->isVisible());
        BOOST_TEST(button->isChecked() == checked);
        BOOST_TEST(clicked.count() == 0);
        BOOST_TEST(widget.findChild<CustomMonomerDialog*>() == nullptr);

        // Ensure a regression to a blocking menu cannot hang this test.
        bool watchdog_fired = false;
        QTimer watchdog;
        watchdog.setSingleShot(true);
        QObject::connect(&watchdog, &QTimer::timeout, menu,
                         [menu, &watchdog_fired]() {
                             watchdog_fired = true;
                             menu->hide();
                         });
        watchdog.start(500);
        QTest::mouseRelease(button, Qt::LeftButton);
        watchdog.stop();
        BOOST_TEST(!watchdog_fired);
        BOOST_TEST(menu->isVisible());
        BOOST_TEST(clicked.count() == 1);
        BOOST_TEST(button->isChecked() == checked);
        BOOST_TEST(widget.findChild<CustomMonomerDialog*>() == nullptr);
        menu->hide();

        QEnterEvent enter(button->rect().center(), button->rect().center(),
                          button->mapToGlobal(button->rect().center()));
        QApplication::sendEvent(button, &enter);
        QTest::mouseClick(button, Qt::LeftButton);
        BOOST_TEST(menu->isVisible());
        BOOST_TEST(clicked.count() == 2);
        BOOST_TEST(button->isChecked() == checked);
        BOOST_TEST(widget.findChild<CustomMonomerDialog*>() == nullptr);
        BOOST_TEST(scene->m_sketcher_model->getDrawTool() == draw_tool);
        // Dismissal through the title bar or another window need not deliver
        // a leave event to the button that opened the menu.
        menu->hide();
        BOOST_TEST(!button->underMouse());
        BOOST_TEST(!button->isDown());
        BOOST_TEST(button->isChecked() == checked);

        menu->actions().front()->trigger();
        auto* dialog = button->findChild<CustomMonomerDialog*>();
        BOOST_REQUIRE(dialog != nullptr);
        BOOST_TEST(button->isChecked() == checked);
        dialog->reject();
        BOOST_TEST(button->isChecked() == checked);
        BOOST_TEST(scene->m_sketcher_model->getDrawTool() == draw_tool);
    }
}

/**
 * Menu actions follow the selected tab and forward accepted custom monomers
 * through the button to the model.
 */
BOOST_DATA_TEST_CASE(custom_monomer_menu_actions,
                     bdata::make(std::vector<ChainType>{
                         ChainType::PEPTIDE, ChainType::RNA, ChainType::CHEM}),
                     chain_type)
{
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    auto* button = widget.findChild<CustomMonomerButton*>("custom_monomer_btn");
    BOOST_REQUIRE(button != nullptr);
    auto* menu = button->findChild<QMenu*>();
    BOOST_REQUIRE(menu != nullptr);
    BOOST_REQUIRE_EQUAL(menu->actions().size(), 3);
    BOOST_TEST(menu->actions()[0]->text() == "Sketch Residue...");
    if (chain_type == ChainType::RNA) {
        widget.findChild<QToolButton*>("nucleic_monomer_btn")->click();
        BOOST_TEST(menu->actions()[0]->text() == "Sketch Base...");
        widget.findChild<QToolButton*>("amino_monomer_btn")->click();
        BOOST_TEST(menu->actions()[0]->text() == "Sketch Residue...");
        widget.findChild<QToolButton*>("nucleic_monomer_btn")->click();
    }
    menu->actions()[chain_type == ChainType::CHEM ? 2 : 0]->trigger();
    auto* dialog = button->findChild<CustomMonomerDialog*>();
    BOOST_REQUIRE(dialog != nullptr);
    BOOST_TEST(dialog->isVisible());
    BOOST_TEST(!button->isChecked());
    const QString expected_title =
        chain_type == ChainType::PEPTIDE ? "Define Custom Peptide Residue"
        : chain_type == ChainType::RNA   ? "Define Custom Nucleic Acid Base"
                                         : "Define Custom Structure";
    BOOST_TEST(dialog->windowTitle() == expected_title);
    dialog->addSMILES("CC");
    dialog->accept();
    BOOST_TEST(model.getDrawTool() == DrawTool::CUSTOM_MONOMER);
    const auto monomer = model.getValue(ModelKey::CUSTOM_MONOMER)
                             .value<std::pair<QString, ChainType>>();
    BOOST_TEST(monomer.first == "CC");
    BOOST_CHECK(monomer.second == chain_type);
    BOOST_TEST(button->isChecked());
}

/**
 * Only hovered or checked custom monomer buttons request a native menu arrow.
 */
BOOST_AUTO_TEST_CASE(custom_monomer_menu_indicator)
{
    class RecordingStyle : public QProxyStyle
    {
      public:
        mutable bool m_painted = false;
        mutable bool m_has_menu = false;

        void drawComplexControl(ComplexControl control,
                                const QStyleOptionComplex* option,
                                QPainter* painter,
                                const QWidget* widget) const override
        {
            if (control == CC_ToolButton) {
                const auto* button_option =
                    qstyleoption_cast<const QStyleOptionToolButton*>(option);
                m_painted = true;
                m_has_menu =
                    button_option->features & QStyleOptionToolButton::HasMenu;
            }
            QProxyStyle::drawComplexControl(control, option, painter, widget);
        }
    } style;
    CustomMonomerButton button;
    button.setStyle(&style);
    button.resize(100, 32);
    for (const bool enabled : {false, true}) {
        for (const bool checked : {false, true}) {
            for (const bool hovered : {false, true}) {
                button.setEnabled(enabled);
                button.setChecked(checked);
                button.setAttribute(Qt::WA_UnderMouse, hovered);
                style.m_painted = false;
                QPixmap image(button.size());
                button.render(&image);
                BOOST_TEST(style.m_painted);
                BOOST_TEST(style.m_has_menu ==
                           (checked || (enabled && hovered)));
            }
        }
    }
}

/**
 * Verify that unknown monomer buttons use the unknown monomer styling. If these
 * buttons are converted to ModularToolButtons, then the ModularToolButton
 * styling will inadvertently overwrite the UNKNOWN_MONOMER_STYLE.
 */
BOOST_AUTO_TEST_CASE(unknown_monomer_button_styles)
{
    MonomerToolWidget widget;

    for (const auto* button_name : {"unk_btn", "na_n_btn"}) {
        const auto* button = widget.findChild<QAbstractButton*>(button_name);
        BOOST_REQUIRE(button != nullptr);
        const auto style_sheet = button->styleSheet();
        BOOST_TEST_CONTEXT(button->objectName().toStdString())
        {
            BOOST_TEST(style_sheet.contains(QStringLiteral("italic")));
            BOOST_TEST(style_sheet.contains(QStringLiteral("#606060")));
        }
    }
}

/**
 * @return the last-used database monomer button
 */
static MonomerDatabaseLastUsedButton*
get_last_used_button(MonomerToolWidget& widget)
{
    auto* button = widget.findChild<MonomerDatabaseLastUsedButton*>(
        "monomer_db_last_used_btn");
    BOOST_REQUIRE(button != nullptr);
    return button;
}

/**
 * The shared monomer database buttons replace the Unclassified buttons. They
 * sit between the pages and the custom monomer button, outside both pages'
 * button groups, and don't move when the page changes.
 */
BOOST_AUTO_TEST_CASE(monomer_db_buttons_layout)
{
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    QApplication::processEvents();
    for (const auto* name : {"aa_unclassified_btn", "na_unclassified_btn"}) {
        BOOST_TEST(widget.findChild<QWidget*>(name) == nullptr);
    }
    // the unknown monomer buttons have no popups, since their monomers are in
    // the Monomer Database popup's table
    for (const auto* name : {"unk_btn", "na_n_btn"}) {
        BOOST_TEST(widget.findChild<ToolButtonWithPopup*>(name) == nullptr);
    }
    auto* last_used_button = get_last_used_button(widget);
    // the database button shows the same standard menu arrow on hover as the
    // custom monomer button
    auto* db_button = widget.findChild<MenuArrowToolButton*>("monomer_db_btn");
    BOOST_REQUIRE(db_button != nullptr);
    BOOST_TEST(widget.findChild<MenuArrowToolButton*>("custom_monomer_btn") !=
               nullptr);
    BOOST_TEST(last_used_button->group() == nullptr);
    BOOST_TEST(db_button->group() == nullptr);
    BOOST_TEST(!db_button->isCheckable());
    BOOST_TEST(!db_button->icon().isNull());

    auto global_y = [](const QWidget* child) {
        return child->mapToGlobal(QPoint(0, 0)).y();
    };
    auto* line = widget.findChild<QWidget*>("line");
    auto* custom_button = widget.findChild<QWidget*>("custom_monomer_btn");
    BOOST_TEST(global_y(last_used_button) == global_y(db_button));
    BOOST_TEST(global_y(line) < global_y(db_button));
    BOOST_TEST(global_y(db_button) + db_button->height() <=
               global_y(custom_button));
    BOOST_TEST(last_used_button->x() < db_button->x());

    // the buttons don't move when the page changes, so an open popup's anchor
    // stays put
    const auto position = db_button->mapToGlobal(QPoint(0, 0));
    for (const auto* page_button :
         {"nucleic_monomer_btn", "amino_monomer_btn"}) {
        widget.findChild<QAbstractButton*>(page_button)->click();
        QApplication::processEvents();
        BOOST_TEST((db_button->mapToGlobal(QPoint(0, 0)) == position));
    }

    // with no last-used database monomer, the button is blank, so it's
    // disabled and clicking it does nothing
    BOOST_TEST(last_used_button->text().isEmpty());
    BOOST_TEST(!last_used_button->isEnabled());
    BOOST_TEST(!last_used_button->isChecked());
    const auto draw_tool = model.getDrawTool();
    QSignalSpy pinged(&model, &SketcherModel::valuePinged);
    last_used_button->click();
    BOOST_TEST(pinged.empty());
    BOOST_CHECK(model.getDrawTool() == draw_tool);
}

/**
 * The last-used button shows the current page's last-used database monomer
 * and reactivates it. Each page remembers its own monomer.
 */
BOOST_AUTO_TEST_CASE(monomer_db_last_used_button)
{
    using rdkit_extensions::MonomerID;
    ResetMonomerDatabase reset_database;
    load_custom_monomers(R"([
        {"symbol":"pepX","polymer_type":"PEPTIDE","natural_analog":"X",
         "smiles":"CC","name":"Peptide X","monomer_type":"backbone",
         "author":"test"},
        {"symbol":"rnaN","polymer_type":"RNA","natural_analog":"N",
         "smiles":"CCC","name":"Base N","monomer_type":"branch",
         "author":"test"},
        {"symbol":"LongSymbol","polymer_type":"PEPTIDE","natural_analog":"X",
         "smiles":"CN","name":"Long peptide","monomer_type":"backbone",
         "author":"test"}
    ])",
                         3);
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    auto* last_used_button = get_last_used_button(widget);
    auto* aa_page_button =
        widget.findChild<QAbstractButton*>("amino_monomer_btn");
    auto* na_page_button =
        widget.findChild<QAbstractButton*>("nucleic_monomer_btn");
    auto* ala_button = widget.findChild<QAbstractButton*>("ala_btn");

    widget.activateMonomerDbMonomer({"rnaN", ChainType::RNA});
    widget.activateMonomerDbMonomer({"pepX", ChainType::PEPTIDE});
    BOOST_TEST(last_used_button->text() == "pepX");
    BOOST_TEST(last_used_button->toolTip() == "Peptide X");
    BOOST_TEST(last_used_button->isEnabled());
    BOOST_TEST(last_used_button->isChecked());
    BOOST_TEST(!last_used_button->isTextFadedOut());
    BOOST_TEST(!ala_button->isChecked());

    // the button follows the page
    na_page_button->click();
    BOOST_TEST(last_used_button->text() == "rnaN");
    BOOST_TEST(last_used_button->toolTip() == "Base N");
    BOOST_TEST(last_used_button->isChecked());
    aa_page_button->click();
    BOOST_TEST(last_used_button->text() == "pepX");

    // another tool unchecks the button, which then reactivates the monomer
    ala_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(!last_used_button->isChecked());
    BOOST_TEST(last_used_button->text() == "pepX");
    last_used_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
    BOOST_CHECK(model.getMonomerDbMonomer() ==
                (MonomerID{"pepX", ChainType::PEPTIDE}));
    BOOST_CHECK(model.getMonomerToolType() == MonomerToolType::AMINO_ACID);
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::ALA);
    BOOST_TEST(last_used_button->isChecked());
    BOOST_TEST(!ala_button->isChecked());
    // clicking the checked button again keeps it checked
    last_used_button->click();
    BOOST_TEST(last_used_button->isChecked());

    // a long symbol is truncated and faded out like the monomer graphics items
    widget.activateMonomerDbMonomer({"LongSymbol", ChainType::PEPTIDE});
    BOOST_TEST(last_used_button->text() == "LongSymbol");
    BOOST_TEST(last_used_button->isTextFadedOut());
    QPixmap pixmap(last_used_button->size());
    last_used_button->render(&pixmap);

    // removing the monomers blanks the button
    rdkit_extensions::MonomerDatabase::instance().resetMonomerDefinitions();
    BOOST_TEST(last_used_button->text().isEmpty());
    BOOST_TEST(!last_used_button->isEnabled());
    BOOST_TEST(!last_used_button->isChecked());
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(ala_button->isChecked());
}

/**
 * CHEM monomers can be chosen from the Monomer Database popup on either page.
 * They're remembered on the page that they were chosen on and keep their
 * identity, even when a biological monomer has the same symbol.
 */
BOOST_AUTO_TEST_CASE(monomer_db_chem_monomers)
{
    ResetMonomerDatabase reset_database;
    auto scene = TestScene::getScene();
    auto* model = scene->m_sketcher_model;
    model->setValue(ModelKey::TOOL_SET, ToolSet::MONOMERIC);
    MonomerToolWidget widget;
    widget.setModel(model);
    widget.show();

    // Include an empty natural analog, a self analog, and a symbol matching
    // the RNA unknown residue. None may be excluded from the table.
    load_custom_monomers(R"([
        {"symbol":"testChem","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CC","name":"Chemical monomer","monomer_type":"undefined","author":"test"},
        {"symbol":"testSelf","polymer_type":"CHEM","natural_analog":"testSelf",
         "smiles":"CN","name":"Self analog","monomer_type":"undefined","author":"test"},
        {"symbol":"N","polymer_type":"CHEM","natural_analog":"N",
         "smiles":"CCC","name":"Chemical N","monomer_type":"undefined","author":"test"},
        {"symbol":"testChem","polymer_type":"PEPTIDE","natural_analog":"X",
         "smiles":"CCN","name":"Peptide with shared symbol","monomer_type":"backbone","author":"test"},
        {"symbol":"testChem","polymer_type":"RNA","natural_analog":"N",
         "smiles":"CCO","name":"Base with shared symbol","monomer_type":"branch","author":"test"}
    ])",
                         5);

    for (const bool amino_acid : {true, false}) {
        BOOST_TEST_CONTEXT("amino_acid=" << amino_acid)
        {
            widget
                .findChild<QAbstractButton*>(amino_acid ? "amino_monomer_btn"
                                                        : "nucleic_monomer_btn")
                ->click();
            auto* popup = open_monomer_db_popup(widget);
            auto* table = get_monomer_db_table(*popup);
            for (const auto* symbol : {"testSelf", "N"}) {
                BOOST_TEST(find_monomer_db_row(*table, symbol, "Structure")
                               .has_value());
            }
            click_monomer_db_row(*table, "testChem", "Structure");
            BOOST_TEST(popup->isVisible());
            popup->hide();
            const auto selection = model->getMonomerDbMonomer();
            BOOST_TEST(selection.symbol == "testChem");
            BOOST_CHECK(selection.chain_type == ChainType::CHEM);
            BOOST_CHECK(model->getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
            BOOST_CHECK(model->getMonomerToolType() ==
                        (amino_acid ? MonomerToolType::AMINO_ACID
                                    : MonomerToolType::NUCLEIC_ACID));

            // Switching away and back reuses the CHEM monomer rather than the
            // biological monomer with the same symbol
            widget
                .findChild<QAbstractButton*>(amino_acid ? "ala_btn"
                                                        : "na_a_btn")
                ->click();
            get_last_used_button(widget)->click();
            BOOST_CHECK(model->getMonomerDbMonomer().chain_type ==
                        ChainType::CHEM);

            QGraphicsSceneMouseEvent press(QEvent::GraphicsSceneMousePress);
            QGraphicsSceneMouseEvent release(QEvent::GraphicsSceneMouseRelease);
            for (auto* event : {&press, &release}) {
                event->setScenePos(QPointF(amino_acid ? 0 : 200, 0));
                event->setButton(Qt::LeftButton);
                event->setButtons(Qt::LeftButton);
            }
            const auto old_count = scene->m_mol_model->getMol()->getNumAtoms();
            scene->mousePressEvent(&press);
            scene->mouseReleaseEvent(&release);
            const auto* mol = scene->m_mol_model->getMol();
            BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), old_count + 1);
            BOOST_CHECK(get_monomer_type(mol->getAtomWithIdx(old_count)) ==
                        MonomerType::CHEM);
            BOOST_TEST(get_monomer_res_name(mol->getAtomWithIdx(old_count)) ==
                       "testChem");
        }
    }
    // each page remembers its own CHEM monomer
    for (const auto page :
         {MonomerToolType::AMINO_ACID, MonomerToolType::NUCLEIC_ACID}) {
        BOOST_CHECK(model->getMonomerDbMonomer(page) ==
                    (rdkit_extensions::MonomerID{"testChem", ChainType::CHEM}));
    }
}

/**
 * Load a custom monomer database with a PEPTIDE, an RNA and a CHEM monomer
 */
static void load_mixed_db_monomers()
{
    auto result =
        rdkit_extensions::MonomerDatabase::instance().loadMonomersFromJson(R"([
        {"symbol":"pepX","polymer_type":"PEPTIDE","natural_analog":"X",
         "smiles":"CC","name":"Peptide","monomer_type":"backbone",
         "author":"test"},
        {"symbol":"rnaN","polymer_type":"RNA","natural_analog":"N",
         "smiles":"CCC","name":"Base","monomer_type":"branch","author":"test"},
        {"symbol":"chem","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CN","name":"Chem","monomer_type":"undefined",
         "author":"test"}
    ])");
    BOOST_REQUIRE(result.second.empty());
    BOOST_REQUIRE_EQUAL(result.first.size(), 3);
}

/**
 * Confirm that the widget shows the given page, with its page button checked
 */
static void check_visible_page(MonomerToolWidget& widget, bool amino_acid)
{
    auto* stack = widget.findChild<QStackedWidget*>("amino_or_nucleic_stack");
    BOOST_REQUIRE(stack != nullptr);
    BOOST_TEST(stack->currentWidget()->objectName().toStdString() ==
               (amino_acid ? "amino_page" : "nucleic_page"));
    BOOST_TEST(
        widget.findChild<QAbstractButton*>("amino_monomer_btn")->isChecked() ==
        amino_acid);
    BOOST_TEST(widget.findChild<QAbstractButton*>("nucleic_monomer_btn")
                   ->isChecked() == !amino_acid);
}

/**
 * Without a canvas selection, activating a database monomer switches to the
 * monomer's page (CHEM monomers stay on the current page), activates the
 * monomer, and remembers it only on that page
 */
BOOST_AUTO_TEST_CASE(activate_monomer_db_monomer)
{
    using rdkit_extensions::MonomerID;
    ResetMonomerDatabase reset_database;
    load_mixed_db_monomers();
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    const MonomerID pep{"pepX", ChainType::PEPTIDE};
    const MonomerID rna{"rnaN", ChainType::RNA};
    const MonomerID chem{"chem", ChainType::CHEM};
    const MonomerID none{"", ChainType::PEPTIDE};
    auto* last_used_button = get_last_used_button(widget);

    struct Expected {
        MonomerID monomer;
        bool amino_acid_page;
        MonomerID aa_slot;
        MonomerID na_slot;
    };
    for (const auto& expected : {
             // an RNA monomer switches from the default AA page to the NA page
             Expected{rna, false, none, rna},
             // CHEM stays on the current page
             Expected{chem, false, none, chem},
             // a peptide switches to the AA page and leaves the NA page's
             // last-used database monomer alone
             Expected{pep, true, pep, chem},
             Expected{chem, true, chem, chem},
         }) {
        BOOST_TEST_CONTEXT(expected.monomer.symbol)
        {
            widget.activateMonomerDbMonomer(expected.monomer);
            const auto page = expected.amino_acid_page
                                  ? MonomerToolType::AMINO_ACID
                                  : MonomerToolType::NUCLEIC_ACID;
            BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
            BOOST_CHECK(model.getMonomerToolType() == page);
            BOOST_CHECK(model.getMonomerDbMonomer() == expected.monomer);
            BOOST_CHECK(model.getMonomerDbMonomer(
                            MonomerToolType::AMINO_ACID) == expected.aa_slot);
            BOOST_CHECK(model.getMonomerDbMonomer(
                            MonomerToolType::NUCLEIC_ACID) == expected.na_slot);
            BOOST_TEST((model.getDrawToolToRestore(page) ==
                        DrawTool::MONOMER_DB_MONOMER));
            check_visible_page(widget, expected.amino_acid_page);
            BOOST_TEST(last_used_button->isChecked());
            BOOST_TEST(last_used_button->text().toStdString() ==
                       expected.monomer.symbol);
        }
    }
    // activating database monomers leaves the pages' standard tools alone
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::ALA);
    BOOST_CHECK(model.getNucleicAcidTool() == NucleicAcidTool::RNA_NUCLEOTIDE);

    // an empty monomer is ignored
    QSignalSpy pinged(&model, &SketcherModel::valuePinged);
    widget.activateMonomerDbMonomer(none);
    BOOST_TEST(pinged.empty());
    BOOST_CHECK(model.getMonomerDbMonomer() == chem);
}

/**
 * Without a canvas selection, activating a monomer from a standard monomer
 * button's long-press popup switches to the button's page and activates the
 * monomer through that button, leaving the pages' last-used database monomers
 * alone. A monomer that's the standard monomer of one button and an analog in
 * another button's popup (e.g. dR) belongs to its own button. A monomer that
 * isn't in any popup is ignored.
 */
BOOST_AUTO_TEST_CASE(activate_popup_monomer)
{
    using rdkit_extensions::MonomerID;
    ResetMonomerDatabase reset_database;
    load_mixed_db_monomers();
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    const MonomerID pep{"pepX", ChainType::PEPTIDE};
    widget.activateMonomerDbMonomer(pep);
    widget.findChild<QAbstractButton*>("nucleic_monomer_btn")->click();
    BOOST_CHECK(model.getMonomerToolType() == MonomerToolType::NUCLEIC_ACID);
    auto* last_used_button = get_last_used_button(widget);

    BOOST_TEST(widget.activatePopupMonomer({"meA", ChainType::PEPTIDE}));
    BOOST_CHECK(model.getMonomerToolType() == MonomerToolType::AMINO_ACID);
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::ALA);
    BOOST_TEST(model.getValueString(ModelKey::AMINO_ACID_SYMBOL) == "meA");
    BOOST_TEST((model.getDrawToolToRestore(MonomerToolType::AMINO_ACID) ==
                DrawTool::MONOMER));
    check_visible_page(widget, true);
    auto* ala_button = get_monomer_button(widget, "ala_btn");
    BOOST_TEST(ala_button->isChecked());
    BOOST_TEST(ala_button->text() == "meA");
    BOOST_CHECK(model.getMonomerDbMonomer(MonomerToolType::AMINO_ACID) == pep);
    BOOST_TEST(!last_used_button->isChecked());

    struct Expected {
        std::string symbol;
        NucleicAcidTool tool;
    };
    for (const auto& [symbol, tool] : {Expected{"dR", NucleicAcidTool::dR},
                                       Expected{"R", NucleicAcidTool::R},
                                       Expected{"P", NucleicAcidTool::P}}) {
        BOOST_TEST_CONTEXT(symbol)
        {
            BOOST_TEST(widget.activatePopupMonomer({symbol, ChainType::RNA}));
            BOOST_CHECK(model.getMonomerToolType() ==
                        MonomerToolType::NUCLEIC_ACID);
            BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
            BOOST_CHECK(model.getNucleicAcidTool() == tool);
            const auto mutation = model.getValue(ModelKey::NUCLEIC_ACID_SYMBOL)
                                      .value<NucleicAcidMutation>();
            BOOST_CHECK(mutation.tool == tool);
            BOOST_TEST(mutation.symbol.toStdString() == symbol);
        }
    }

    // monomers that aren't in a popup, including a peptide with a nucleic
    // acid analog's symbol, are ignored
    QSignalSpy pinged(&model, &SketcherModel::valuePinged);
    for (const auto& monomer : {pep, MonomerID{"chem", ChainType::CHEM},
                                MonomerID{"meA", ChainType::RNA},
                                MonomerID{"", ChainType::PEPTIDE}}) {
        BOOST_TEST_CONTEXT(monomer.symbol)
        {
            BOOST_TEST(!widget.activatePopupMonomer(monomer));
        }
    }
    BOOST_TEST(pinged.empty());
    BOOST_CHECK(model.getNucleicAcidTool() == NucleicAcidTool::P);
}

/**
 * Without a canvas selection, sketching a structure that matches a database
 * monomer in the custom monomer dialog activates the same tool as choosing that
 * monomer from the Monomer Database popup: a monomer from a standard monomer
 * button's long-press popup (e.g. A or dA) is activated through that button,
 * and any other monomer is activated as a database monomer.
 */
BOOST_AUTO_TEST_CASE(custom_monomer_matching_database_entry_activates_tool)
{
    using rdkit_extensions::MonomerID;
    ResetMonomerDatabase reset_database;
    load_mixed_db_monomers();
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    auto* last_used_button = get_last_used_button(widget);
    const MonomerID none{"", ChainType::PEPTIDE};

    struct Expected {
        std::string smiles;
        ChainType chain_type;
        std::string button_name;
        std::string symbol;
    };
    const auto dr_smiles =
        rdkit_extensions::MonomerDatabase::instance().getMonomerSmiles(
            "dR", ChainType::RNA);
    BOOST_REQUIRE(dr_smiles.has_value());
    for (const auto& expected : {
             // alanine is the A button's standard monomer
             Expected{"C[C@H](N[H:1])C(=O)[OH:2]", ChainType::PEPTIDE,
                      "ala_btn", "A"},
             // D-alanine is an analog in the A button's popup
             Expected{"C[C@@H](N[H:1])C(=O)[OH:2]", ChainType::PEPTIDE,
                      "ala_btn", "dA"},
             // dR is an analog in the R button's popup, but it's the dR
             // button's standard monomer
             Expected{*dr_smiles, ChainType::RNA, "na_dr_btn", "dR"},
         }) {
        BOOST_TEST_CONTEXT(expected.symbol)
        {
            accept_custom_monomer(widget, expected.smiles, expected.chain_type);
            BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
            const bool amino_acid_page =
                expected.chain_type == ChainType::PEPTIDE;
            QString symbol;
            if (amino_acid_page) {
                BOOST_CHECK(model.getMonomerToolType() ==
                            MonomerToolType::AMINO_ACID);
                symbol = model.getValueString(ModelKey::AMINO_ACID_SYMBOL);
            } else {
                BOOST_CHECK(model.getMonomerToolType() ==
                            MonomerToolType::NUCLEIC_ACID);
                symbol = model.getValue(ModelKey::NUCLEIC_ACID_SYMBOL)
                             .value<NucleicAcidMutation>()
                             .symbol;
            }
            BOOST_TEST(symbol.toStdString() == expected.symbol);
            check_visible_page(widget, amino_acid_page);
            auto* button = get_monomer_button(widget, expected.button_name);
            BOOST_TEST(button->isChecked());
            BOOST_TEST(button->text().toStdString() == expected.symbol);
            BOOST_TEST(!last_used_button->isChecked());
        }
    }
    // none of the monomers became a last-used database monomer
    BOOST_CHECK(model.getMonomerDbMonomer(MonomerToolType::AMINO_ACID) == none);
    BOOST_CHECK(model.getMonomerDbMonomer(MonomerToolType::NUCLEIC_ACID) ==
                none);

    // a monomer that isn't in a popup is activated as a database monomer
    const MonomerID pep{"pepX", ChainType::PEPTIDE};
    accept_custom_monomer(widget, "CC", ChainType::PEPTIDE);
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
    BOOST_CHECK(model.getMonomerToolType() == MonomerToolType::AMINO_ACID);
    BOOST_CHECK(model.getMonomerDbMonomer() == pep);
    BOOST_TEST(last_used_button->isChecked());
}

/**
 * Each page restores its own last monomeric tool: its database monomer, or its
 * standard monomer. A page never restores a database tool without a database
 * monomer.
 */
BOOST_AUTO_TEST_CASE(monomer_db_page_switching)
{
    using rdkit_extensions::MonomerID;
    ResetMonomerDatabase reset_database;
    load_mixed_db_monomers();
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    const MonomerID pep{"pepX", ChainType::PEPTIDE};
    const MonomerID rna{"rnaN", ChainType::RNA};
    auto* aa_page_button =
        widget.findChild<QAbstractButton*>("amino_monomer_btn");
    auto* na_page_button =
        widget.findChild<QAbstractButton*>("nucleic_monomer_btn");
    widget.activateMonomerDbMonomer(rna);
    widget.activateMonomerDbMonomer(pep);

    for (const bool amino_acid : {false, true, false}) {
        (amino_acid ? aa_page_button : na_page_button)->click();
        BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
        BOOST_CHECK(model.getMonomerDbMonomer() == (amino_acid ? pep : rna));
        check_visible_page(widget, amino_acid);
        BOOST_TEST(get_last_used_button(widget)->isChecked());
        BOOST_TEST(get_last_used_button(widget)->text() ==
                   (amino_acid ? "pepX" : "rnaN"));
    }

    // a standard tool replaces the NA page's DB tool as its last monomeric
    // tool, but doesn't clear its last-used DB monomer
    auto* na_a_button = widget.findChild<QAbstractButton*>("na_a_btn");
    na_a_button->click();
    BOOST_CHECK(model.getNucleicAcidTool() == NucleicAcidTool::A);
    aa_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
    BOOST_CHECK(model.getMonomerDbMonomer() == pep);
    na_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getNucleicAcidTool() == NucleicAcidTool::A);
    BOOST_CHECK(model.getMonomerDbMonomer() == rna);
    BOOST_TEST(na_a_button->isChecked());

    // a page whose last tool was its database monomer tool never restores it
    // without a last-used database monomer, and restores its standard tool
    // instead
    model.setValues({{ModelKey::AMINO_ACID_DB_MONOMER,
                      QVariant::fromValue(MonomerID{"", ChainType::PEPTIDE})}});
    aa_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getMonomerToolType() == MonomerToolType::AMINO_ACID);
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::ALA);
    check_visible_page(widget, true);
    BOOST_TEST(widget.findChild<QAbstractButton*>("ala_btn")->isChecked());
}

/**
 * Each page restores its own CHEM database monomer. A CHEM monomer belongs on
 * either page, so restoring it on a page switch must store it on the page being
 * switched to, not on the page being left.
 */
BOOST_AUTO_TEST_CASE(monomer_db_page_switching_chem)
{
    using rdkit_extensions::MonomerID;
    ResetMonomerDatabase reset_database;
    auto result =
        rdkit_extensions::MonomerDatabase::instance().loadMonomersFromJson(R"([
        {"symbol":"CHM1","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CN","name":"Chem 1","monomer_type":"undefined",
         "author":"test"},
        {"symbol":"CHM2","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CO","name":"Chem 2","monomer_type":"undefined",
         "author":"test"}
    ])");
    BOOST_REQUIRE(result.second.empty());
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    const MonomerID chem1{"CHM1", ChainType::CHEM};
    const MonomerID chem2{"CHM2", ChainType::CHEM};
    auto* aa_page_button =
        widget.findChild<QAbstractButton*>("amino_monomer_btn");
    auto* na_page_button =
        widget.findChild<QAbstractButton*>("nucleic_monomer_btn");
    aa_page_button->click();
    widget.activateMonomerDbMonomer(chem2);
    na_page_button->click();
    widget.activateMonomerDbMonomer(chem1);
    BOOST_CHECK(model.getMonomerDbMonomer(MonomerToolType::AMINO_ACID) ==
                chem2);
    BOOST_CHECK(model.getMonomerDbMonomer(MonomerToolType::NUCLEIC_ACID) ==
                chem1);

    for (const bool amino_acid : {true, false, true}) {
        (amino_acid ? aa_page_button : na_page_button)->click();
        BOOST_CHECK(model.getMonomerToolType() ==
                    (amino_acid ? MonomerToolType::AMINO_ACID
                                : MonomerToolType::NUCLEIC_ACID));
        BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
        BOOST_CHECK(model.getMonomerDbMonomer() ==
                    (amino_acid ? chem2 : chem1));
        // the other page's last-used database monomer is untouched
        BOOST_CHECK(model.getMonomerDbMonomer(
                        amino_acid ? MonomerToolType::NUCLEIC_ACID
                                   : MonomerToolType::AMINO_ACID) ==
                    (amino_acid ? chem1 : chem2));
        check_visible_page(widget, amino_acid);
    }
}

/**
 * Sketch a custom monomer through the custom monomer button's menu, as a user
 * would. The menu offers a monomer of the current page's chain type, or a CHEM
 * structure.
 */
static void sketch_custom_monomer(MonomerToolWidget& widget, bool chem,
                                  const QString& smiles)
{
    auto* button = widget.findChild<CustomMonomerButton*>("custom_monomer_btn");
    BOOST_REQUIRE(button != nullptr);
    auto* menu = button->findChild<QMenu*>();
    BOOST_REQUIRE(menu != nullptr);
    menu->actions()[chem ? 2 : 0]->trigger();
    // Earlier dialogs are deleted later, so find the one that's open
    CustomMonomerDialog* dialog = nullptr;
    for (auto* child : button->findChildren<CustomMonomerDialog*>()) {
        if (child->isVisible()) {
            dialog = child;
        }
    }
    BOOST_REQUIRE(dialog != nullptr);
    dialog->addSMILES(smiles.toStdString());
    dialog->accept();
}

/**
 * Switching to the other page and straight back restores the connection tool
 * that was active, on either page
 */
BOOST_DATA_TEST_CASE(page_round_trip_restores_connection_tool,
                     bdata::make({true, false}) *
                         bdata::make({"covalent_or_disulfide_btn",
                                      "hbond_btn"}),
                     start_on_amino_acid_page, connection_button_name)
{
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    auto* aa_page_button =
        widget.findChild<QAbstractButton*>("amino_monomer_btn");
    auto* na_page_button =
        widget.findChild<QAbstractButton*>("nucleic_monomer_btn");
    auto* start_page_button =
        start_on_amino_acid_page ? aa_page_button : na_page_button;
    auto* other_page_button =
        start_on_amino_acid_page ? na_page_button : aa_page_button;
    auto* connection_button =
        widget.findChild<QAbstractButton*>(connection_button_name);
    BOOST_REQUIRE(connection_button != nullptr);
    start_page_button->click();
    connection_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMERIC_CONNECTION);
    const auto connection_tool =
        model.getValueInt(ModelKey::MONOMERIC_CONNECTION_TOOL);

    // the other page restores its own standard tool
    other_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(!connection_button->isChecked());

    start_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMERIC_CONNECTION);
    BOOST_TEST(model.getValueInt(ModelKey::MONOMERIC_CONNECTION_TOOL) ==
               connection_tool);
    check_visible_page(widget, start_on_amino_acid_page);
    BOOST_TEST(connection_button->isChecked());
}

/**
 * Switching pages while a shared tool (select, move-rotate or erase) is active
 * keeps that tool active and doesn't disturb either page's last monomeric tool
 */
BOOST_DATA_TEST_CASE(page_round_trip_keeps_shared_tool,
                     bdata::make({DrawTool::SELECT, DrawTool::MOVE_ROTATE,
                                  DrawTool::ERASE}),
                     shared_tool)
{
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    auto* aa_page_button =
        widget.findChild<QAbstractButton*>("amino_monomer_btn");
    auto* na_page_button =
        widget.findChild<QAbstractButton*>("nucleic_monomer_btn");
    auto* hbond_button = widget.findChild<QAbstractButton*>("hbond_btn");
    auto* na_c_button = widget.findChild<QAbstractButton*>("na_c_btn");
    // the amino acid page's last tool is the H-bond tool, and the nucleic acid
    // page's is C
    model.setValue(ModelKey::DRAW_TOOL, DrawTool::MONOMER);
    hbond_button->click();
    na_page_button->click();
    na_c_button->click();
    BOOST_REQUIRE(model.getDrawTool() == DrawTool::MONOMER);

    model.setValue(ModelKey::DRAW_TOOL, shared_tool);
    for (const bool amino_acid : {true, false, true}) {
        (amino_acid ? aa_page_button : na_page_button)->click();
        BOOST_CHECK(model.getDrawTool() == shared_tool);
        BOOST_CHECK(model.getMonomerToolType() ==
                    (amino_acid ? MonomerToolType::AMINO_ACID
                                : MonomerToolType::NUCLEIC_ACID));
        check_visible_page(widget, amino_acid);
        BOOST_TEST(!hbond_button->isChecked());
        BOOST_TEST(!na_c_button->isChecked());
    }
    BOOST_CHECK(model.getDrawToolToRestore(MonomerToolType::AMINO_ACID) ==
                DrawTool::MONOMERIC_CONNECTION);
    BOOST_CHECK(model.getDrawToolToRestore(MonomerToolType::NUCLEIC_ACID) ==
                DrawTool::MONOMER);

    // a monomeric tool chosen afterwards is recorded as usual, and the other
    // page still restores its own tool
    widget.findChild<QAbstractButton*>("gly_btn")->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::GLY);
    na_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getNucleicAcidTool() == NucleicAcidTool::C);
    BOOST_TEST(na_c_button->isChecked());
    aa_page_button->click();
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::GLY);
    BOOST_TEST(widget.findChild<QAbstractButton*>("gly_btn")->isChecked());
}

/**
 * Switching to the other page and straight back restores a custom monomer
 * tool, as long as the shared stored custom monomer still belongs on the page
 */
BOOST_AUTO_TEST_CASE(page_round_trip_restores_custom_monomer_tool)
{
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    auto* aa_page_button =
        widget.findChild<QAbstractButton*>("amino_monomer_btn");
    auto* na_page_button =
        widget.findChild<QAbstractButton*>("nucleic_monomer_btn");
    auto* custom_button =
        widget.findChild<QAbstractButton*>("custom_monomer_btn");
    auto* ala_button = widget.findChild<QAbstractButton*>("ala_btn");
    auto check_custom_monomer = [&](const QString& smiles,
                                    ChainType chain_type) {
        BOOST_CHECK(model.getDrawTool() == DrawTool::CUSTOM_MONOMER);
        const auto monomer = model.getCustomMonomer();
        BOOST_TEST(monomer.first == smiles);
        BOOST_CHECK(monomer.second == chain_type);
        BOOST_TEST(custom_button->isChecked());
    };

    // a custom peptide on the amino acid page
    aa_page_button->click();
    sketch_custom_monomer(widget, /*chem=*/false, "CC");
    check_custom_monomer("CC", ChainType::PEPTIDE);
    na_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(!custom_button->isChecked());
    aa_page_button->click();
    check_custom_monomer("CC", ChainType::PEPTIDE);
    check_visible_page(widget, true);

    // a custom base on the nucleic acid page replaces the stored peptide, so
    // the amino acid page falls back to its standard tool
    na_page_button->click();
    sketch_custom_monomer(widget, /*chem=*/false, "CCC");
    check_custom_monomer("CCC", ChainType::RNA);
    aa_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getAminoAcidTool() == AminoAcidTool::ALA);
    BOOST_TEST(ala_button->isChecked());
    na_page_button->click();
    check_custom_monomer("CCC", ChainType::RNA);
    check_visible_page(widget, false);

    // a CHEM custom monomer can be restored on either page
    sketch_custom_monomer(widget, /*chem=*/true, "CO");
    check_custom_monomer("CO", ChainType::CHEM);
    aa_page_button->click();
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    na_page_button->click();
    check_custom_monomer("CO", ChainType::CHEM);
    check_visible_page(widget, false);
}

/**
 * The page follows MONOMER_TOOL_TYPE under every draw tool
 */
BOOST_DATA_TEST_CASE(monomer_page_follows_model,
                     bdata::make({DrawTool::SELECT, DrawTool::MOVE_ROTATE,
                                  DrawTool::MONOMERIC_CONNECTION,
                                  DrawTool::MONOMER}),
                     draw_tool)
{
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    model.setValue(ModelKey::DRAW_TOOL, draw_tool);
    for (const bool amino_acid : {false, true}) {
        model.setValue(ModelKey::MONOMER_TOOL_TYPE,
                       amino_acid ? MonomerToolType::AMINO_ACID
                                  : MonomerToolType::NUCLEIC_ACID);
        check_visible_page(widget, amino_acid);
    }
}

/**
 * Removing an inactive page's database monomer means that returning to the
 * page restores its standard fallback tool
 */
BOOST_AUTO_TEST_CASE(monomer_db_repair_inactive_page_fallback)
{
    using rdkit_extensions::MonomerID;
    auto& db = rdkit_extensions::MonomerDatabase::instance();
    ResetMonomerDatabase reset_database;
    load_mixed_db_monomers();
    SketcherModel model;
    MonomerToolWidget widget;
    widget.setModel(&model);
    widget.show();
    widget.activateMonomerDbMonomer({"rnaN", ChainType::RNA});
    widget.activateMonomerDbMonomer({"ac", ChainType::PEPTIDE});
    db.resetMonomerDefinitions();
    // the AA page's core monomer is still available
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER_DB_MONOMER);
    BOOST_CHECK(model.getMonomerDbMonomer() ==
                (MonomerID{"ac", ChainType::PEPTIDE}));
    BOOST_TEST(get_last_used_button(widget)->text() == "ac");
    widget.findChild<QAbstractButton*>("nucleic_monomer_btn")->click();
    BOOST_TEST(get_last_used_button(widget)->text().isEmpty());
    BOOST_CHECK(model.getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(model.getNucleicAcidTool() == NucleicAcidTool::RNA_NUCLEOTIDE);
    BOOST_TEST(widget.findChild<QAbstractButton*>("na_rna_btn")->isChecked());
}

} // namespace sketcher
} // namespace schrodinger
