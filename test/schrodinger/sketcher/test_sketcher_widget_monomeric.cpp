#define BOOST_TEST_MODULE sketcher_widget_monomeric_test

#include <functional>
#include <optional>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include <QAbstractButton>
#include <QCoreApplication>
#include <QCursor>
#include <QDialogButtonBox>
#include <QGraphicsSceneHelpEvent>
#include <QImage>
#include <QPainter>
#include <QKeyEvent>
#include <QAction>
#include <QMouseEvent>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QSignalSpy>
#include <QStackedWidget>
#include <QString>
#include <QTextEdit>

#include <rdkit/GraphMol/GraphMol.h>
#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>
#include <fmt/format.h>

#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/sketcher/dialog/custom_monomer_dialog.h"
#include "schrodinger/sketcher/dialog/message_box_dialog.h"
#include "schrodinger/sketcher/dialog/paste_in_text_dialog.h"
#include "schrodinger/sketcher/menu/cut_copy_action_manager.h"
#include "schrodinger/sketcher/menu/monomer_context_menu.h"
#include "schrodinger/sketcher/molviewer/coord_utils.h"
#include "schrodinger/sketcher/molviewer/monomer_constants.h"
#include "schrodinger/sketcher/molviewer/monomer_utils.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"
#include "schrodinger/sketcher/sketcher_widget.h"
#include "schrodinger/sketcher/ui/ui_sketcher_widget.h"
#include "schrodinger/sketcher/widget/monomer_tool_widget.h"
#include "schrodinger/sketcher/widget/sketcher_top_bar.h"
#include "custom_monomer_test_helpers.h"
#include "monomer_database_test_helpers.h"
#include "monomer_database_update_test_data.h"
#include "sketcher_widget_test_fixture.h"
#include "test_common.h"

/**
 * Tests for SketcherWidget that involve monomeric models or tools. Tests for
 * all other SketcherWidget functionality are in test_sketcher_widget.cpp.
 */

using namespace schrodinger::sketcher;
using schrodinger::rdkit_extensions::ChainType;
using schrodinger::rdkit_extensions::Format;

BOOST_TEST_DONT_PRINT_LOG_VALUE(ChainType)
BOOST_TEST_DONT_PRINT_LOG_VALUE(Format)

namespace schrodinger
{
namespace sketcher
{
MAKE_ENUM_LOGGABLE(AminoAcidTool)
MAKE_ENUM_LOGGABLE(MonomerToolType)
MAKE_ENUM_LOGGABLE(NucleicAcidTool)
MAKE_ENUM_LOGGABLE(StdNucleobase)
} // namespace sketcher
} // namespace schrodinger

BOOST_GLOBAL_FIXTURE(TestWidgetFixture);

static void send_key_press(TestSketcherWidget& sk, Qt::Key key,
                           const QString& text)
{
    QKeyEvent event(QEvent::KeyPress, key, Qt::NoModifier, text);
    QCoreApplication::sendEvent(&sk, &event);
    QCoreApplication::processEvents();
}

/**
 * Move the cursor over the specified atom (i.e. monomer) so that it is the
 * hovered item for keyboard shortcuts.
 */
static void hover_over_atom(TestSketcherWidget& sk, unsigned int atom_idx)
{
    const auto* mol = sk.m_mol_model->getMol();
    auto scene_pos = to_scene_xy(mol->getConformer().getAtomPos(atom_idx));
    auto* view = sk.m_ui->view;
    view->centerOn(scene_pos);
    QCoreApplication::processEvents();
    QCursor::setPos(view->mapToGlobal(view->mapFromScene(scene_pos)));
    QCoreApplication::processEvents();
}

static void click_scene_center(TestSketcherWidget& sk)
{
    auto* viewport = sk.m_ui->view->viewport();
    const auto click_pos = viewport->rect().center();
    const auto global_click_pos = viewport->mapToGlobal(click_pos);
    QMouseEvent mouse_press(QEvent::MouseButtonPress, click_pos,
                            global_click_pos, Qt::LeftButton, Qt::LeftButton,
                            Qt::NoModifier);
    QCoreApplication::sendEvent(viewport, &mouse_press);
    QMouseEvent mouse_release(QEvent::MouseButtonRelease, click_pos,
                              global_click_pos, Qt::LeftButton, Qt::NoButton,
                              Qt::NoModifier);
    QCoreApplication::sendEvent(viewport, &mouse_release);
    QCoreApplication::processEvents();
}

static void set_nucleic_acid_tool(TestSketcherWidget& sk, NucleicAcidTool tool)
{
    sk.m_sketcher_model->setValues(
        {{ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::MONOMER)},
         {ModelKey::TOOL_SET, QVariant::fromValue(ToolSet::MONOMERIC)},
         {ModelKey::MONOMER_TOOL_TYPE,
          QVariant::fromValue(MonomerToolType::NUCLEIC_ACID)},
         {ModelKey::NUCLEIC_ACID_TOOL, QVariant::fromValue(tool)},
         {ModelKey::NUCLEIC_ACID_SYMBOL,
          QVariant::fromValue(NucleicAcidMutation{tool, ""})}});
    QCoreApplication::processEvents();
}

static void set_amino_acid_tool(TestSketcherWidget& sk, AminoAcidTool tool)
{
    sk.m_sketcher_model->setValues(
        {{ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::MONOMER)},
         {ModelKey::TOOL_SET, QVariant::fromValue(ToolSet::MONOMERIC)},
         {ModelKey::MONOMER_TOOL_TYPE,
          QVariant::fromValue(MonomerToolType::AMINO_ACID)},
         {ModelKey::AMINO_ACID_TOOL, QVariant::fromValue(tool)},
         {ModelKey::AMINO_ACID_SYMBOL,
          QString::fromStdString(AMINO_ACID_TOOL_TO_RES_NAME.at(tool))}});
    QCoreApplication::processEvents();
}

/**
 * Cut/copy of monomeric content driven by the menu actions must round-trip
 * back to monomers on paste, not become atoms.  The convert layer downgrades
 * monomeric mols to atomistic for non-sequence formats, so the action manager
 * has to emit a format that preserves the monomeric structure (currently a
 * lossless pickle, RDMOL_BINARY_BASE64, which also preserves coordinates).
 */
BOOST_AUTO_TEST_CASE(test_cut_copy_paste_monomeric)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);

    CutCopyActionManager mgr(nullptr);
    mgr.setModel(sk.m_sketcher_model);
    QObject::connect(&mgr, &CutCopyActionManager::cutRequested, &sk,
                     &TestSketcherWidget::cut);
    QObject::connect(&mgr, &CutCopyActionManager::copyRequested, &sk,
                     &TestSketcherWidget::copy);

    // 5 peptide monomers
    sk.importText("PEPTIDE1{A.C.D.E.F}$$$$V2.0", Format::HELM);
    BOOST_TEST_REQUIRE(sk.m_mol_model->isMonomeric());
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 5u);

    // Select 4 of the 5 monomers, leaving one in the scene after cut
    auto* mol = sk.m_mol_model->getMol();
    std::unordered_set<const RDKit::Atom*> to_select{
        mol->getAtomWithIdx(0), mol->getAtomWithIdx(1), mol->getAtomWithIdx(2),
        mol->getAtomWithIdx(3)};
    sk.m_mol_model->select(to_select, {}, {}, {}, {}, SelectMode::SELECT);
    BOOST_TEST_REQUIRE(sk.m_mol_model->getSelectedAtoms().size() == 4u);

    mgr.m_cut_action->trigger();
    BOOST_TEST(sk.m_mol_model->isMonomeric());
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 1u);

    // Paste must add the 4 cut monomers back; pre-fix the clipboard held
    // atomistic V3000 and paste was rejected by the type guard against the
    // monomeric scene (or, in an empty scene, silently produced atoms).
    sk.paste();
    BOOST_TEST(sk.m_mol_model->isMonomeric());
    BOOST_TEST(sk.getRDKitMolecule()->getNumAtoms() == 5u);

    // Copy All of monomers and paste should double the content as monomers
    sk.clear();
    sk.importText("PEPTIDE1{A.C.D}$$$$V2.0", Format::HELM);
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 3u);
    mgr.m_copy_action->trigger();
    sk.paste();
    BOOST_TEST(sk.m_mol_model->isMonomeric());
    BOOST_TEST(sk.getRDKitMolecule()->getNumAtoms() == 6u);

    // Copy with a partial selection should also round-trip as monomers
    sk.clear();
    sk.importText("PEPTIDE1{A.C.D.E}$$$$V2.0", Format::HELM);
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 4u);
    auto* mol2 = sk.m_mol_model->getMol();
    sk.m_mol_model->select({mol2->getAtomWithIdx(0), mol2->getAtomWithIdx(1)},
                           {}, {}, {}, {}, SelectMode::SELECT);
    BOOST_TEST_REQUIRE(sk.m_mol_model->getSelectedAtoms().size() == 2u);
    mgr.m_copy_action->trigger();
    sk.paste();
    BOOST_TEST(sk.m_mol_model->isMonomeric());
    BOOST_TEST(sk.getRDKitMolecule()->getNumAtoms() == 6u);

    // Cut All (everything selected) clears the scene; paste should restore
    // the monomers preserving their relative layout (the pickle round-trip
    // carries the conformer through, so the chain layout engine doesn't
    // re-spread them on import).
    sk.clear();
    sk.importText("PEPTIDE1{A.C.D}$$$$V2.0", Format::HELM);
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 3u);
    std::vector<RDGeom::Point3D> original_offsets;
    {
        const auto& conf = sk.getRDKitMolecule()->getConformer();
        const auto& origin = conf.getAtomPos(0);
        for (unsigned int i = 1; i < 3; ++i) {
            original_offsets.push_back(conf.getAtomPos(i) - origin);
        }
    }
    sk.m_mol_model->selectAll();
    mgr.m_cut_action->trigger();
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 0u);
    // Other apps see HELM; the pickle stays on the sketcher-private MIME.
    BOOST_TEST(sk.m_clipboard_text.find("PEPTIDE1") != std::string::npos);
    BOOST_TEST(!sk.m_clipboard_binary.empty());
    sk.paste();
    BOOST_TEST(sk.m_mol_model->isMonomeric());
    BOOST_TEST_REQUIRE(sk.getRDKitMolecule()->getNumAtoms() == 3u);
    {
        const auto& conf = sk.getRDKitMolecule()->getConformer();
        const auto& origin = conf.getAtomPos(0);
        for (unsigned int i = 1; i < 3; ++i) {
            const auto pasted_offset = conf.getAtomPos(i) - origin;
            const auto& original_offset = original_offsets[i - 1];
            BOOST_TEST(pasted_offset.x == original_offset.x,
                       boost::test_tools::tolerance(1e-6));
            BOOST_TEST(pasted_offset.y == original_offset.y,
                       boost::test_tools::tolerance(1e-6));
        }
    }
}

BOOST_AUTO_TEST_CASE(test_sidebar_conversion_history)
{
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* model = sk.m_mol_model;
    auto* tools = sk.m_sketcher_model;
    auto* history = sk.m_undo_stack;
    auto* atom = sk.findChild<QAbstractButton*>("atomistic_btn");
    auto* mono = sk.findChild<QAbstractButton*>("monomeric_btn");
    auto* stack = sk.findChild<QStackedWidget*>("atomistic_or_monomeric_stack");
    BOOST_REQUIRE(atom && mono && stack);
    tools->setValue(ModelKey::DRAW_TOOL, DrawTool::ATOM);
    sk.addFromString("PEPTIDE1{A.G}|PEPTIDE2{C}$$$$V2.0", Format::HELM);
    const auto smiles = sk.getString(Format::SMILES);
    model->translateByVector({13.0, -4.0, 0.0});
    const auto original = model->getMol()->getConformer().getAtomPos(0);
    auto check = [&](bool monomeric) {
        BOOST_TEST(model->isMonomeric() == monomeric);
        BOOST_TEST(atom->isEnabled());
        BOOST_TEST(mono->isEnabled());
        BOOST_TEST(atom->isChecked() == !monomeric);
        BOOST_TEST(mono->isChecked() == monomeric);
        BOOST_CHECK(tools->getToolSet() ==
                    (monomeric ? ToolSet::MONOMERIC : ToolSet::ATOMISTIC));
        BOOST_CHECK(stack->currentWidget()->objectName() ==
                    (monomeric ? "monomeric_page" : "atomistic_page"));
        if (!model->hasSelection()) {
            BOOST_TEST(is_monomeric_draw_tool(tools->getDrawTool()) ==
                       monomeric);
        }
        BOOST_TEST(sk.getString(Format::SMILES) == smiles);
        const auto* mol = model->getMol();
        BOOST_REQUIRE(mol->getNumAtoms() >= 3);
        BOOST_TEST((mol->getNumAtoms() == 3) == monomeric);
        const auto& conf = mol->getConformer();
        if (monomeric) {
            BOOST_TEST((conf.getAtomPos(0) - original).length() == 0.0);
        }
        BOOST_TEST((conf.getAtomPos(0) - conf.getAtomPos(1)).length() > 0.0);
    };
    check(true);
    model->selectAll();
    const int before = history->index();
    mono->click();
    BOOST_TEST(history->index() == before);
    atom->click();
    BOOST_TEST(history->index() == before + 1);
    BOOST_TEST(!model->hasSelection());
    check(false);
    history->undo();
    BOOST_TEST(model->getSelectedAtoms().size() == 3);
    check(true);
    history->redo();
    check(false);
    // Select All activates a tool shared by both palettes. Switch back to
    // drawing to exercise tool restoration during conversion and undo.
    BOOST_CHECK(tools->getDrawTool() == DrawTool::SELECT);
    tools->setValue(ModelKey::DRAW_TOOL, DrawTool::ATOM);
    mono->click();
    BOOST_TEST(history->index() == before + 2);
    check(true);
    history->undo();
    check(false);
    history->redo();
    check(true);
}

BOOST_AUTO_TEST_CASE(test_sidebar_conversion_failure)
{
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    // The atomistic converter cannot assign hydrogen bonds to an A-A pair.
    sk.addFromString("RNA1{R(A)P}|RNA2{R(A)P}$RNA1,RNA2,2:pair-2:pair$$$V2.0",
                     Format::HELM);
    const auto helm = sk.getString(Format::HELM);
    const auto before = sk.m_undo_stack->index();
    sk.findChild<QAbstractButton*>("atomistic_btn")->click();
    BOOST_TEST(sk.m_undo_stack->index() == before);
    BOOST_TEST(sk.getString(Format::HELM) == helm);
    BOOST_CHECK(sk.m_sketcher_model->getToolSet() == ToolSet::MONOMERIC);
    BOOST_TEST(sk.findChild<QAbstractButton*>("monomeric_btn")->isChecked());
    auto* error = sk.findChild<MessageBoxDialog*>();
    BOOST_REQUIRE(error != nullptr);
    error->close();
}

BOOST_AUTO_TEST_CASE(test_sidebar_multiple_pluses_with_molecule)
{
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* model = sk.m_mol_model;
    auto* mono = sk.findChild<QAbstractButton*>("monomeric_btn");
    model->addAtom(Element::C, {0.0, 0.0, 0.0});
    BOOST_TEST(mono->isEnabled());
    model->addNonMolecularObject(NonMolecularType::RXN_PLUS, {2.0, 0.0, 0.0});
    model->addNonMolecularObject(NonMolecularType::RXN_PLUS, {4.0, 0.0, 0.0});
    BOOST_TEST(!mono->isEnabled());
    sk.m_undo_stack->undo();
    BOOST_TEST(!mono->isEnabled());
    sk.m_undo_stack->undo();
    BOOST_TEST(mono->isEnabled());
    sk.m_undo_stack->redo();
    BOOST_TEST(!mono->isEnabled());
}

/**
 * Reaction arrows and plus signs prevent switching to monomeric tools until
 * the last reaction object is removed, including after undoing edits.
 */
BOOST_DATA_TEST_CASE(test_reaction_objects_prevent_monomeric_tools_SKETCH_2925,
                     boost::unit_test::data::make({false, true}),
                     reaction_arrow)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* model = sk.m_mol_model;
    auto* sketcher_model = sk.m_sketcher_model;
    auto* atomistic_button = sk.findChild<QAbstractButton*>("atomistic_btn");
    auto* monomeric_button = sk.findChild<QAbstractButton*>("monomeric_btn");
    BOOST_REQUIRE(atomistic_button != nullptr);
    BOOST_REQUIRE(monomeric_button != nullptr);

    auto check_workspace_type = [&](bool empty) {
        BOOST_TEST(model->isEmpty() == empty);
        BOOST_TEST(sketcher_model->getMoleculeType() ==
                   (empty ? MoleculeType::EMPTY : MoleculeType::ATOMISTIC));
        BOOST_TEST(atomistic_button->isEnabled());
        BOOST_TEST(monomeric_button->isEnabled() == empty);
    };
    check_workspace_type(true);
    model->addNonMolecularObject(reaction_arrow ? NonMolecularType::RXN_ARROW
                                                : NonMolecularType::RXN_PLUS,
                                 {0.0, 0.0, 0.0});
    check_workspace_type(false);
    monomeric_button->click();
    BOOST_CHECK(sketcher_model->getToolSet() == ToolSet::ATOMISTIC);
    BOOST_CHECK_THROW(sk.addFromString("PEPTIDE1{A}$$$$V2.0", Format::HELM),
                      std::runtime_error);

    sk.m_undo_stack->undo();
    check_workspace_type(true);
    monomeric_button->click();
    BOOST_CHECK(sketcher_model->getToolSet() == ToolSet::MONOMERIC);
    atomistic_button->click();
    sk.m_undo_stack->redo();
    check_workspace_type(false);

    model->addAtom(Element::C, {5.0, 0.0, 0.0});
    check_workspace_type(false);
    model->remove({model->getMol()->getAtomWithIdx(0)}, {}, {}, {}, {});
    check_workspace_type(false);
    model->remove({}, {}, {}, {}, model->getNonMolecularObjects());
    check_workspace_type(true);
    sk.m_undo_stack->undo();
    check_workspace_type(false);
    sk.m_undo_stack->redo();
    check_workspace_type(true);
    sk.m_undo_stack->undo();
    sk.clear();
    check_workspace_type(true);
}

/**
 * Switching to the ATOM palette from a monomeric tool restores the
 * previous atomistic tool, including the tool used for the next canvas click.
 */
BOOST_DATA_TEST_CASE(
    test_monomeric_switch_to_atomistic_tool,
    boost::unit_test::data::make({DrawTool::ATOM, DrawTool::BOND}) *
        boost::unit_test::data::make({DrawTool::MONOMER,
                                      DrawTool::CUSTOM_MONOMER,
                                      DrawTool::MONOMER_DB_MONOMER,
                                      DrawTool::MONOMERIC_CONNECTION}),
    previous_tool, monomeric_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* model = sk.m_sketcher_model;
    model->setValue(ModelKey::DRAW_TOOL, previous_tool);
    model->setValues(
        {{ModelKey::TOOL_SET, QVariant::fromValue(ToolSet::MONOMERIC)},
         {ModelKey::DRAW_TOOL, QVariant::fromValue(monomeric_tool)},
         {ModelKey::CUSTOM_MONOMER, QVariant::fromValue(std::make_pair(
                                        QString("CC"), ChainType::PEPTIDE))}});
    BOOST_REQUIRE(model->getDrawTool() == monomeric_tool);

    auto* atomistic_button = sk.findChild<QAbstractButton*>("atomistic_btn");
    BOOST_REQUIRE(atomistic_button != nullptr);
    BOOST_REQUIRE(atomistic_button->isEnabled());
    atomistic_button->click();
    BOOST_REQUIRE(model->getToolSet() == ToolSet::ATOMISTIC);
    BOOST_REQUIRE(model->getDrawTool() == previous_tool);

    sk.show();
    QCoreApplication::processEvents();
    click_scene_center(sk);
    const auto* mol = sk.m_mol_model->getMol();
    BOOST_REQUIRE(mol->getNumAtoms() > 0);
    for (const auto* atom : mol->atoms()) {
        BOOST_TEST(!is_atom_monomeric(atom));
    }
}

/**
 * Verify that an amino acid keyboard shortcut rebuilds the scene tool with the
 * newly selected amino acid.
 */
BOOST_AUTO_TEST_CASE(test_amino_acid_shortcut_updates_scene_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.m_sketcher_model->setValues(
        {{ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::MONOMER)},
         {ModelKey::TOOL_SET, QVariant::fromValue(ToolSet::MONOMERIC)},
         {ModelKey::MONOMER_TOOL_TYPE,
          QVariant::fromValue(MonomerToolType::AMINO_ACID)},
         {ModelKey::AMINO_ACID_TOOL, QVariant::fromValue(AminoAcidTool::ALA)},
         {ModelKey::AMINO_ACID_SYMBOL, QString("A")}});

    sk.show();
    QCoreApplication::processEvents();

    send_key_press(sk, Qt::Key_C, "c");
    click_scene_center(sk);

    BOOST_TEST(sk.getString(Format::HELM) == "PEPTIDE1{C}$$$$V2.0");
}

/**
 * Verify shortcuts update full nucleotide tools, including that P has no
 * effect on an RNA or DNA nucleotide tool.
 */
BOOST_AUTO_TEST_CASE(test_full_nucleotide_shortcuts_update_scene_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    set_nucleic_acid_tool(sk, NucleicAcidTool::RNA_NUCLEOTIDE);
    sk.show();
    QCoreApplication::processEvents();

    sk.clear();
    send_key_press(sk, Qt::Key_C, "c");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{R(C)P}$$$$V2.0");

    sk.clear();
    send_key_press(sk, Qt::Key_D, "d");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{[dR](A)P}$$$$V2.0");

    sk.clear();
    send_key_press(sk, Qt::Key_T, "t");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{[dR](T)P}$$$$V2.0");

    sk.clear();
    send_key_press(sk, Qt::Key_P, "p");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{[dR](T)P}$$$$V2.0");
}

/**
 * Verify base and sugar shortcuts update a custom nucleotide scene tool.
 */
BOOST_AUTO_TEST_CASE(test_custom_nucleotide_shortcuts_update_scene_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    set_nucleic_acid_tool(sk, NucleicAcidTool::CUSTOM_NUCLEOTIDE);
    sk.m_sketcher_model->setValue(
        ModelKey::CUSTOM_NUCLEOTIDE,
        QVariant::fromValue(
            std::tuple<QString, QString, QString>{"dR", "T", "P"}));
    sk.show();
    QCoreApplication::processEvents();

    sk.clear();
    send_key_press(sk, Qt::Key_C, "c");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{[dR](C)P}$$$$V2.0");

    sk.clear();
    send_key_press(sk, Qt::Key_R, "r");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{R(C)P}$$$$V2.0");
}

/**
 * Verify shortcuts switch between individual nucleic acid monomer tools.
 */
BOOST_AUTO_TEST_CASE(test_nucleic_acid_monomer_shortcuts_update_scene_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    set_nucleic_acid_tool(sk, NucleicAcidTool::N);
    sk.show();
    QCoreApplication::processEvents();

    sk.clear();
    send_key_press(sk, Qt::Key_A, "a");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{A}$$$$V2.0");

    sk.clear();
    send_key_press(sk, Qt::Key_R, "r");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{R}$$$$V2.0");

    sk.clear();
    send_key_press(sk, Qt::Key_P, "p");
    click_scene_center(sk);
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{P}$$$$V2.0");
}

static void check_all_monomers_have_res_name(const RDKit::ROMol& mol,
                                             std::string_view res_name)
{
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        BOOST_TEST(get_monomer_res_name(mol.getAtomWithIdx(i)) == res_name);
    }
}

static void check_nucleic_acid_base_mutation(const RDKit::ROMol& mol,
                                             std::string_view base_res_name)
{
    int base_count = 0;
    int sugar_count = 0;
    int phosphate_count = 0;
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        auto* atom = mol.getAtomWithIdx(i);
        auto type = get_monomer_type(atom);
        if (type == MonomerType::NA_BASE) {
            BOOST_TEST(get_monomer_res_name(atom) == base_res_name);
            ++base_count;
        } else if (type == MonomerType::NA_SUGAR) {
            BOOST_TEST(get_monomer_res_name(atom) == "R");
            ++sugar_count;
        } else if (type == MonomerType::NA_PHOSPHATE) {
            BOOST_TEST(get_monomer_res_name(atom) == "P");
            ++phosphate_count;
        } else {
            BOOST_FAIL("Monomer had its type unexpectedly changed");
        }
    }
    // R(X)P.R(X)P = 2 bases, 2 sugars, 2 phosphates
    BOOST_TEST(base_count == 2);
    BOOST_TEST(sugar_count == 2);
    BOOST_TEST(phosphate_count == 2);
}

/**
 * Verify that pinging AMINO_ACID_SYMBOL with a selection mutates the selected
 * peptide monomers.
 */
BOOST_DATA_TEST_CASE(test_pingMutateMonomersPeptide,
                     boost::unit_test::data::make({true, false}),
                     database_monomer)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{A.G.L}$$$$V2.0");
    auto model = sk.m_mol_model;

    // select all monomers
    model->selectAll();
    BOOST_TEST(sk.m_sketcher_model->hasActiveSelection());

    // ping AMINO_ACID_SYMBOL with "C" to mutate all selected peptides
    if (database_monomer) {
        sk.m_sketcher_model->pingValue(
            ModelKey::AMINO_ACID_DB_MONOMER,
            schrodinger::rdkit_extensions::MonomerID{"C", ChainType::PEPTIDE});
    } else {
        sk.m_sketcher_model->pingValue(ModelKey::AMINO_ACID_SYMBOL,
                                       QVariant::fromValue(QString("C")));
    }

    // verify all monomers are now "C" (cysteine)
    const auto* mol = model->getMol();
    check_all_monomers_have_res_name(*mol, "C");
}

/** Typed CHEM selections mutate CHEMs without changing biological monomers. */
BOOST_AUTO_TEST_CASE(test_pingMutateChemMonomers)
{
    auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    ResetMonomerDatabase reset_database;
    const auto result = db.loadMonomersFromJson(R"([
        {"symbol":"chemOne","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CC","name":"First CHEM","monomer_type":"undefined","author":"test"},
        {"symbol":"chemTwo","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CN","name":"Second CHEM","monomer_type":"undefined","author":"test"}
    ])");
    BOOST_REQUIRE(result.second.empty());
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* model = sk.m_mol_model;
    model->addMonomer("chemOne", ChainType::CHEM, {0.0, 0.0, 0.0});
    model->addMonomer("A", ChainType::PEPTIDE, {5.0, 0.0, 0.0});
    model->addMonomer("C", ChainType::RNA, {10.0, 0.0, 0.0});
    sk.m_sketcher_model->setValue(ModelKey::TOOL_SET, ToolSet::MONOMERIC);
    model->selectAll();
    for (const bool amino_acid : {true, false}) {
        const auto before =
            get_monomer_res_name(model->getMol()->getAtomWithIdx(0));
        sk.findChild<QAbstractButton*>(amino_acid ? "amino_monomer_btn"
                                                  : "nucleic_monomer_btn")
            ->click();
        BOOST_CHECK(sk.m_sketcher_model->getDrawTool() == DrawTool::SELECT);
        BOOST_TEST(get_monomer_res_name(model->getMol()->getAtomWithIdx(0)) ==
                   before);
        // With a canvas selection, the Monomer Database popup opens in
        // mutation mode, where clicking a row mutates the selection
        auto* popup = open_monomer_db_popup(sk);
        BOOST_TEST(popup->isMutationMode());
        click_monomer_db_row(*get_monomer_db_table(*popup),
                             amino_acid ? "chemTwo" : "chemOne");
        BOOST_TEST(popup->isVisible());
        popup->hide();
        const auto* mol = model->getMol();
        BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), 3);
        BOOST_TEST(get_monomer_res_name(mol->getAtomWithIdx(0)) ==
                   (amino_acid ? "chemTwo" : "chemOne"));
        BOOST_CHECK(get_monomer_type(mol->getAtomWithIdx(0)) ==
                    MonomerType::CHEM);
        BOOST_TEST(get_monomer_res_name(mol->getAtomWithIdx(1)) == "A");
        BOOST_TEST(get_monomer_res_name(mol->getAtomWithIdx(2)) == "C");
        BOOST_CHECK(sk.m_sketcher_model->getDrawTool() == DrawTool::SELECT);
    }
    // Mutation stores each page's last-used database monomer, but keeps each
    // page's last monomeric tool
    using schrodinger::rdkit_extensions::MonomerID;
    BOOST_CHECK(
        sk.m_sketcher_model->getMonomerDbMonomer(MonomerToolType::AMINO_ACID) ==
        (MonomerID{"chemTwo", ChainType::CHEM}));
    BOOST_CHECK(sk.m_sketcher_model->getMonomerDbMonomer(
                    MonomerToolType::NUCLEIC_ACID) ==
                (MonomerID{"chemOne", ChainType::CHEM}));
    BOOST_CHECK(sk.m_sketcher_model->getAminoAcidTool() == AminoAcidTool::ALA);
    BOOST_CHECK(sk.m_sketcher_model->getNucleicAcidTool() ==
                NucleicAcidTool::RNA_NUCLEOTIDE);
    model->clearSelection();
    auto* last_used_button =
        sk.findChild<QAbstractButton*>("monomer_db_last_used_btn");
    BOOST_REQUIRE(last_used_button != nullptr);
    BOOST_TEST(last_used_button->text() == "chemOne");
    last_used_button->click();
    BOOST_CHECK(sk.m_sketcher_model->getDrawTool() ==
                DrawTool::MONOMER_DB_MONOMER);
    model->clear();
    auto* atomistic_button = sk.findChild<QAbstractButton*>("atomistic_btn");
    BOOST_REQUIRE(atomistic_button->isEnabled());
    atomistic_button->click();
    BOOST_CHECK(sk.m_sketcher_model->getToolSet() == ToolSet::ATOMISTIC);
    sk.findChild<QAbstractButton*>("monomeric_btn")->click();
    BOOST_CHECK(sk.m_sketcher_model->getDrawTool() ==
                DrawTool::MONOMER_DB_MONOMER);
    BOOST_TEST(last_used_button->isChecked());
    const auto monomer = sk.m_sketcher_model->getMonomerDbMonomer();
    BOOST_TEST(monomer.symbol == "chemOne");
    BOOST_CHECK(monomer.chain_type == ChainType::CHEM);

    // The AA page's last monomeric tool is still a standard monomer, so
    // toggling on that page restores the standard tool rather than its DB
    // monomer
    sk.findChild<QAbstractButton*>("amino_monomer_btn")->click();
    BOOST_CHECK(sk.m_sketcher_model->getDrawTool() == DrawTool::MONOMER);
    atomistic_button->click();
    sk.findChild<QAbstractButton*>("monomeric_btn")->click();
    BOOST_CHECK(sk.m_sketcher_model->getDrawTool() == DrawTool::MONOMER);
    BOOST_CHECK(sk.m_sketcher_model->getMonomerToolType() ==
                MonomerToolType::AMINO_ACID);
}

/**
 * Find the monomer tool widget in the side bar
 */
static MonomerToolWidget* get_monomer_tool_widget(TestSketcherWidget& sk)
{
    auto* widget = dynamic_cast<MonomerToolWidget*>(
        sk.findChild<QWidget*>("monomeric_wdg"));
    BOOST_REQUIRE(widget != nullptr);
    return widget;
}

/**
 * Switching to the atomistic tools and straight back restores the monomeric
 * tool that was active: a standard monomer, a connection tool, a custom
 * monomer or a database monomer
 */
BOOST_AUTO_TEST_CASE(test_tool_set_round_trip_restores_monomeric_tool)
{
    using schrodinger::rdkit_extensions::MonomerID;
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* sketcher_model = sk.m_sketcher_model;
    auto* widget = get_monomer_tool_widget(sk);
    auto* atomistic_button = sk.findChild<QAbstractButton*>("atomistic_btn");
    auto* monomeric_button = sk.findChild<QAbstractButton*>("monomeric_btn");
    BOOST_REQUIRE(atomistic_button != nullptr);
    BOOST_REQUIRE(monomeric_button != nullptr);
    auto click = [&sk](const char* name) {
        auto* button = sk.findChild<QAbstractButton*>(name);
        BOOST_REQUIRE(button != nullptr);
        button->click();
    };
    auto set_custom_monomer = [sketcher_model](const QString& smiles,
                                               ChainType chain_type) {
        sketcher_model->setValues(
            {{ModelKey::DRAW_TOOL,
              QVariant::fromValue(DrawTool::CUSTOM_MONOMER)},
             {ModelKey::CUSTOM_MONOMER,
              QVariant::fromValue(std::make_pair(smiles, chain_type))}});
    };
    const MonomerID ac{"ac", ChainType::PEPTIDE};

    struct RoundTripCase {
        std::string description;
        bool amino_acid_page;
        std::function<void()> choose_tool;
        DrawTool expected_draw_tool;
    };
    const std::vector<RoundTripCase> cases = {
        {"standard monomer", true, [&]() { click("gly_btn"); },
         DrawTool::MONOMER},
        {"H-bond connection", true, [&]() { click("hbond_btn"); },
         DrawTool::MONOMERIC_CONNECTION},
        {"covalent connection on the NA page", false,
         [&]() { click("covalent_or_disulfide_btn"); },
         DrawTool::MONOMERIC_CONNECTION},
        {"CHEM custom monomer", true,
         [&]() { set_custom_monomer("CO", ChainType::CHEM); },
         DrawTool::CUSTOM_MONOMER},
        {"custom base on the NA page", false,
         [&]() { set_custom_monomer("CCC", ChainType::RNA); },
         DrawTool::CUSTOM_MONOMER},
        {"database monomer", true,
         [&]() { widget->activateMonomerDbMonomer(ac); },
         DrawTool::MONOMER_DB_MONOMER},
    };
    for (const auto& round_trip : cases) {
        BOOST_TEST_CONTEXT(round_trip.description)
        {
            monomeric_button->click();
            BOOST_REQUIRE(sketcher_model->getToolSet() == ToolSet::MONOMERIC);
            click(round_trip.amino_acid_page ? "amino_monomer_btn"
                                             : "nucleic_monomer_btn");
            round_trip.choose_tool();
            BOOST_REQUIRE(sketcher_model->getDrawTool() ==
                          round_trip.expected_draw_tool);
            const auto page = sketcher_model->getMonomerToolType();
            const auto amino_acid_tool = sketcher_model->getAminoAcidTool();
            const auto custom_monomer = sketcher_model->getCustomMonomer();
            const auto db_monomer = sketcher_model->getMonomerDbMonomer();

            atomistic_button->click();
            BOOST_CHECK(sketcher_model->getToolSet() == ToolSet::ATOMISTIC);
            BOOST_CHECK(sketcher_model->getDrawTool() == DrawTool::ATOM);

            monomeric_button->click();
            BOOST_CHECK(sketcher_model->getToolSet() == ToolSet::MONOMERIC);
            BOOST_CHECK(sketcher_model->getDrawTool() ==
                        round_trip.expected_draw_tool);
            BOOST_CHECK(sketcher_model->getMonomerToolType() == page);
            BOOST_CHECK(sketcher_model->getAminoAcidTool() == amino_acid_tool);
            BOOST_TEST((sketcher_model->getCustomMonomer() == custom_monomer));
            BOOST_CHECK(sketcher_model->getMonomerDbMonomer() == db_monomer);
        }
    }
}

/**
 * With a canvas selection, activating a database monomer mutates the matching
 * selected monomers once, stores the monomer as its page's last-used database
 * monomer and switches the page, without changing the draw tool or the page's
 * standard tool
 */
BOOST_DATA_TEST_CASE(test_activate_monomer_db_monomer_with_selection,
                     boost::unit_test::data::make({DrawTool::SELECT,
                                                   DrawTool::MOVE_ROTATE}),
                     draw_tool)
{
    using schrodinger::rdkit_extensions::MonomerID;
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{A.G}$$$$V2.0");
    auto* sketcher_model = sk.m_sketcher_model;
    sketcher_model->setValues(
        {{ModelKey::TOOL_SET, QVariant::fromValue(ToolSet::MONOMERIC)},
         {ModelKey::MONOMER_TOOL_TYPE,
          QVariant::fromValue(MonomerToolType::NUCLEIC_ACID)}});
    sk.m_mol_model->selectAll();
    sketcher_model->setValue(ModelKey::DRAW_TOOL, draw_tool);
    BOOST_REQUIRE(sketcher_model->hasActiveSelection());
    auto* widget = get_monomer_tool_widget(sk);
    auto* amino_page_button =
        widget->findChild<QAbstractButton*>("amino_monomer_btn");
    auto* nucleic_page_button =
        widget->findChild<QAbstractButton*>("nucleic_monomer_btn");
    BOOST_TEST(nucleic_page_button->isChecked());

    QSignalSpy pinged(sketcher_model, &SketcherModel::valuePinged);
    const int undo_count = sk.m_undo_stack->count();
    const MonomerID peptide{"meG", ChainType::PEPTIDE};
    widget->activateMonomerDbMonomer(peptide);
    check_all_monomers_have_res_name(*sk.m_mol_model->getMol(), "meG");
    BOOST_TEST(sk.m_undo_stack->count() == undo_count + 1);
    BOOST_CHECK(sketcher_model->getDrawTool() == draw_tool);
    BOOST_CHECK(sketcher_model->getMonomerToolType() ==
                MonomerToolType::AMINO_ACID);
    BOOST_TEST(amino_page_button->isChecked());
    BOOST_CHECK(sketcher_model->getMonomerDbMonomer() == peptide);
    BOOST_CHECK(sketcher_model->getAminoAcidTool() == AminoAcidTool::ALA);
    for (const auto& args : pinged) {
        const auto key = args.at(0).value<ModelKey>();
        BOOST_CHECK(key != ModelKey::AMINO_ACID_TOOL);
        BOOST_CHECK(key != ModelKey::DRAW_TOOL);
    }

    // A monomer whose type doesn't match the selection switches the page and
    // updates the page's last-used database monomer, but doesn't mutate
    // anything
    const MonomerID base{"A", ChainType::RNA};
    widget->activateMonomerDbMonomer(base);
    check_all_monomers_have_res_name(*sk.m_mol_model->getMol(), "meG");
    BOOST_TEST(sk.m_undo_stack->count() == undo_count + 1);
    BOOST_CHECK(sketcher_model->getDrawTool() == draw_tool);
    BOOST_CHECK(sketcher_model->getMonomerToolType() ==
                MonomerToolType::NUCLEIC_ACID);
    BOOST_TEST(nucleic_page_button->isChecked());
    BOOST_CHECK(sketcher_model->getMonomerDbMonomer() == base);
    BOOST_CHECK(sketcher_model->getMonomerDbMonomer(
                    MonomerToolType::AMINO_ACID) == peptide);
    BOOST_CHECK(sketcher_model->getNucleicAcidTool() ==
                NucleicAcidTool::RNA_NUCLEOTIDE);
}

/**
 * Repairing the database monomer state after a database change never mutates
 * a canvas selection or changes the selection tool
 */
BOOST_DATA_TEST_CASE(test_monomer_db_repair_with_selection,
                     boost::unit_test::data::make({DrawTool::SELECT,
                                                   DrawTool::MOVE_ROTATE}),
                     draw_tool)
{
    using schrodinger::rdkit_extensions::MonomerID;
    auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    ResetMonomerDatabase reset_database;
    const auto result = db.loadMonomersFromJson(R"([
        {"symbol":"chemOne","polymer_type":"CHEM","natural_analog":"",
         "smiles":"CC","name":"First CHEM","monomer_type":"undefined","author":"test"}
    ])");
    BOOST_REQUIRE(result.second.empty());
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{A.G}$$$$V2.0");
    auto* sketcher_model = sk.m_sketcher_model;
    sketcher_model->setValue(ModelKey::TOOL_SET, ToolSet::MONOMERIC);
    auto* widget = get_monomer_tool_widget(sk);
    const MonomerID chem{"chemOne", ChainType::CHEM};
    widget->activateMonomerDbMonomer(chem);
    BOOST_REQUIRE(sketcher_model->getDrawTool() ==
                  DrawTool::MONOMER_DB_MONOMER);
    sk.m_mol_model->selectAll();
    sketcher_model->setValue(ModelKey::DRAW_TOOL, draw_tool);
    const auto helm_before = sk.getString(Format::HELM);
    const int undo_count = sk.m_undo_stack->count();

    QSignalSpy pinged(sketcher_model, &SketcherModel::valuePinged);
    db.resetMonomerDefinitions();
    BOOST_TEST(pinged.empty());
    BOOST_TEST(sk.getString(Format::HELM) == helm_before);
    BOOST_TEST(sk.m_undo_stack->count() == undo_count);
    BOOST_CHECK(sketcher_model->getDrawTool() == draw_tool);
    BOOST_TEST(sketcher_model->getMonomerDbMonomer().symbol.empty());
    BOOST_CHECK(sketcher_model->getAminoAcidTool() == AminoAcidTool::ALA);
    BOOST_TEST(sketcher_model->hasActiveSelection());
}

/**
 * Verify that pinging CUSTOM_MONOMER mutates selected monomers of the matching
 * chain type, but does not mutate a selected monomer of a different type.
 */
BOOST_AUTO_TEST_CASE(test_pingMutateCustomMonomer)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto model = sk.m_mol_model;
    model->addMonomer("A", ChainType::PEPTIDE, {0.0, 0.0, 0.0});
    model->selectAll();

    sk.m_sketcher_model->pingValue(
        ModelKey::CUSTOM_MONOMER,
        QVariant::fromValue(std::make_pair(QString("CC"), ChainType::PEPTIDE)));

    const auto* monomer = model->getMol()->getAtomWithIdx(0);
    std::string smiles_symbol;
    BOOST_REQUIRE(monomer->getPropIfPresent("smilesSymbol", smiles_symbol));
    BOOST_TEST(smiles_symbol == "CC");

    // CUSTOM_MONOMER derives the target monomer type from its ChainType, so a
    // CHEM custom monomer must not replace the selected peptide monomer.
    sk.m_sketcher_model->pingValue(
        ModelKey::CUSTOM_MONOMER,
        QVariant::fromValue(std::make_pair(QString("NN"), ChainType::CHEM)));

    monomer = model->getMol()->getAtomWithIdx(0);
    BOOST_REQUIRE(monomer->getPropIfPresent("smilesSymbol", smiles_symbol));
    BOOST_TEST(smiles_symbol == "CC");
}

/**
 * Verify that an amino acid keyboard shortcut with a selection mutates the
 * selected peptide monomers. Tested with both the amino acid tools active on
 * the side bar and the nucleic acid tools active, since the keyboard shortcuts
 * should follow the selection. The side bar should switch to the amino acid
 * page (SKETCH-2846), but the active tool should not change.
 */
BOOST_DATA_TEST_CASE(test_shortcutMutateMonomersPeptide,
                     boost::unit_test::data::make({false, true}), set_na_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    if (set_na_tool) {
        set_nucleic_acid_tool(sk, NucleicAcidTool::N);
    } else {
        set_amino_acid_tool(sk, AminoAcidTool::ALA);
    }
    sk.addFromString("PEPTIDE1{A.G.L}$$$$V2.0");
    auto model = sk.m_mol_model;
    auto* sketcher_model = sk.m_sketcher_model;
    auto amino_acid_tool = sketcher_model->getAminoAcidTool();
    auto nucleic_acid_tool = sketcher_model->getNucleicAcidTool();

    model->selectAll();
    BOOST_TEST(sketcher_model->hasActiveSelection());
    auto draw_tool = sketcher_model->getDrawTool();

    send_key_press(sk, Qt::Key_C, "c");

    check_all_monomers_have_res_name(*model->getMol(), "C");
    BOOST_TEST(sketcher_model->getMonomerToolType() ==
               MonomerToolType::AMINO_ACID);
    BOOST_TEST(sketcher_model->getDrawTool() == draw_tool);
    BOOST_TEST(sketcher_model->getAminoAcidTool() == amino_acid_tool);
    BOOST_TEST(sketcher_model->getNucleicAcidTool() == nucleic_acid_tool);

    // a single undo reverts the mutation
    sk.m_undo_stack->undo();
    BOOST_TEST(sk.getString(Format::HELM) == "PEPTIDE1{A.G.L}$$$$V2.0");
}

/**
 * Verify that pinging NUCLEIC_ACID_TOOL with a base tool only mutates bases,
 * leaving sugars and phosphates unchanged.
 */
BOOST_AUTO_TEST_CASE(test_pingMutateMonomersNucleicAcidBase)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("RNA1{R(A)P.R(G)P}$$$$V2.0");
    auto model = sk.m_mol_model;

    model->selectAll();
    BOOST_TEST(sk.m_sketcher_model->hasActiveSelection());

    // Ping NUCLEIC_ACID_SYMBOL with a NucleicAcidMutation carrying both the
    // tool (target slot type) and the symbol — only bases should change.
    sk.m_sketcher_model->pingValue(
        ModelKey::NUCLEIC_ACID_SYMBOL,
        NucleicAcidMutation{NucleicAcidTool::U, "U"});

    check_nucleic_acid_base_mutation(*model->getMol(), "U");
}

/**
 * Verify that a nucleic acid keyboard shortcut with a selection only mutates
 * bases, leaving sugars and phosphates unchanged. Tested with both the nucleic
 * acid tools active on the side bar and the amino acid tools active, since the
 * keyboard shortcuts should follow the selection. The side bar should switch to
 * the nucleic acid page (SKETCH-2846), but the active tool should not change.
 */
BOOST_DATA_TEST_CASE(test_shortcutMutateMonomersNucleicAcidBase,
                     boost::unit_test::data::make({true, false}), set_na_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    if (set_na_tool) {
        set_nucleic_acid_tool(sk, NucleicAcidTool::N);
    } else {
        set_amino_acid_tool(sk, AminoAcidTool::ALA);
    }
    sk.addFromString("RNA1{R(A)P.R(G)P}$$$$V2.0");
    auto model = sk.m_mol_model;
    auto* sketcher_model = sk.m_sketcher_model;
    auto amino_acid_tool = sketcher_model->getAminoAcidTool();
    auto nucleic_acid_tool = sketcher_model->getNucleicAcidTool();

    model->selectAll();
    BOOST_TEST(sketcher_model->hasActiveSelection());
    auto draw_tool = sketcher_model->getDrawTool();

    send_key_press(sk, Qt::Key_U, "u");

    check_nucleic_acid_base_mutation(*model->getMol(), "U");
    BOOST_TEST(sketcher_model->getMonomerToolType() ==
               MonomerToolType::NUCLEIC_ACID);
    BOOST_TEST(sketcher_model->getDrawTool() == draw_tool);
    BOOST_TEST(sketcher_model->getAminoAcidTool() == amino_acid_tool);
    BOOST_TEST(sketcher_model->getNucleicAcidTool() == nucleic_acid_tool);
}

/**
 * Verify that a keyboard shortcut while hovering over a monomer mutates that
 * monomer and switches to the corresponding tool, including when the hovered
 * monomer belongs on the side bar page that isn't currently shown, in which
 * case the side bar switches pages (SKETCH-2846).
 */
BOOST_DATA_TEST_CASE(test_shortcutMutatesHoveredMonomer,
                     boost::unit_test::data::make({false, true}), set_na_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.show();
    auto* sketcher_model = sk.m_sketcher_model;

    // hover over an amino acid
    if (set_na_tool) {
        set_nucleic_acid_tool(sk, NucleicAcidTool::N);
    } else {
        set_amino_acid_tool(sk, AminoAcidTool::ALA);
    }
    sk.addFromString("PEPTIDE1{A}$$$$V2.0");
    hover_over_atom(sk, 0);
    send_key_press(sk, Qt::Key_C, "c");
    BOOST_TEST(sk.getString(Format::HELM) == "PEPTIDE1{C}$$$$V2.0");
    BOOST_TEST(sketcher_model->getMonomerToolType() ==
               MonomerToolType::AMINO_ACID);
    BOOST_TEST(sketcher_model->getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(sketcher_model->getAminoAcidTool() == AminoAcidTool::CYS);

    // a single undo reverts the mutation
    sk.m_undo_stack->undo();
    BOOST_TEST(sk.getString(Format::HELM) == "PEPTIDE1{A}$$$$V2.0");

    // hover over a nucleic acid base
    sk.clear();
    if (set_na_tool) {
        set_nucleic_acid_tool(sk, NucleicAcidTool::N);
    } else {
        set_amino_acid_tool(sk, AminoAcidTool::ALA);
    }
    sk.addFromString("RNA1{R(A)P}$$$$V2.0");
    std::optional<unsigned int> base_idx;
    for (const auto* atom : sk.m_mol_model->getMol()->atoms()) {
        if (get_monomer_type(atom) == MonomerType::NA_BASE) {
            base_idx = atom->getIdx();
        }
    }
    BOOST_REQUIRE(base_idx.has_value());
    hover_over_atom(sk, *base_idx);
    send_key_press(sk, Qt::Key_U, "u");
    BOOST_TEST(sk.getString(Format::HELM) == "RNA1{R(U)P}$$$$V2.0");
    BOOST_TEST(sketcher_model->getMonomerToolType() ==
               MonomerToolType::NUCLEIC_ACID);
    BOOST_TEST(sketcher_model->getDrawTool() == DrawTool::MONOMER);
    BOOST_TEST(sketcher_model->getNucleicAcidTool() == NucleicAcidTool::U);
}

/**
 * Verify that a keyboard shortcut that doesn't apply to the hovered monomer's
 * type (U while hovering over an amino acid with the nucleic acid tools active)
 * ignores the hovered monomer and behaves as if the cursor were over empty
 * space: with a monomer tool active, it switches to the U monomer tool, and
 * with the RNA nucleotide tool active, it changes that tool's base to U.
 */
BOOST_DATA_TEST_CASE(test_shortcutIgnoresHoveredMonomerOfWrongType,
                     boost::unit_test::data::make(
                         {NucleicAcidTool::N, NucleicAcidTool::RNA_NUCLEOTIDE}),
                     initial_tool)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.show();
    auto* sketcher_model = sk.m_sketcher_model;
    set_nucleic_acid_tool(sk, initial_tool);
    sketcher_model->setValue(ModelKey::RNA_NUCLEOBASE, StdNucleobase::A);
    sk.addFromString("PEPTIDE1{A}$$$$V2.0");
    hover_over_atom(sk, 0);
    send_key_press(sk, Qt::Key_U, "u");
    BOOST_TEST(sk.getString(Format::HELM) == "PEPTIDE1{A}$$$$V2.0");
    BOOST_TEST(sketcher_model->getMonomerToolType() ==
               MonomerToolType::NUCLEIC_ACID);
    BOOST_TEST(sketcher_model->getDrawTool() == DrawTool::MONOMER);
    if (initial_tool == NucleicAcidTool::RNA_NUCLEOTIDE) {
        BOOST_TEST(sketcher_model->getNucleicAcidTool() ==
                   NucleicAcidTool::RNA_NUCLEOTIDE);
        BOOST_TEST(sketcher_model->getRNANucleobase() == StdNucleobase::U_OR_T);
    } else {
        BOOST_TEST(sketcher_model->getNucleicAcidTool() == NucleicAcidTool::U);
    }
}

/**
 * Verify that pinging NUCLEIC_ACID_SYMBOL with a custom analog symbol
 * (registered in the monomer database with NATURAL_ANALOG = "A") mutates
 * the selected base monomers to that analog. This exercises the end-to-end
 * popup-analog-selection pipeline at the model level.
 */
BOOST_DATA_TEST_CASE(test_pingMutateMonomersNucleicAcidAnalog,
                     boost::unit_test::data::make({false, true}),
                     database_monomer)
{
    constexpr std::string_view custom_monomer_json =
        ("[{"
         "\"symbol\": \"ModA\","
         "\"polymer_type\": \"RNA\","
         "\"natural_analog\": \"A\","
         "\"smiles\": \"NNNN\","
         "\"core_smiles\": \"NNNN\","
         "\"name\": \"Modified Adenine\","
         "\"monomer_type\": \"Backbone\","
         "\"author\": \"test\","
         "\"pdbcode\": \"MODA\""
         "}]");
    auto& monomer_db =
        schrodinger::rdkit_extensions::MonomerDatabase::instance();
    monomer_db.loadMonomersFromJson(std::string(custom_monomer_json));

    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("RNA1{R(A)P.R(G)P}$$$$V2.0");
    auto model = sk.m_mol_model;

    model->selectAll();
    BOOST_TEST(sk.m_sketcher_model->hasActiveSelection());

    // Both a standard base and a database monomer mutate only bases.
    if (database_monomer) {
        sk.m_sketcher_model->pingValue(
            ModelKey::NUCLEIC_ACID_DB_MONOMER,
            schrodinger::rdkit_extensions::MonomerID{"ModA", ChainType::RNA});
    } else {
        sk.m_sketcher_model->pingValue(
            ModelKey::NUCLEIC_ACID_SYMBOL,
            NucleicAcidMutation{NucleicAcidTool::A, "ModA"});
    }

    const auto* mol = model->getMol();
    int base_count = 0;
    for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
        auto* atom = mol->getAtomWithIdx(i);
        if (get_monomer_type(atom) == MonomerType::NA_BASE) {
            BOOST_TEST(get_monomer_res_name(atom) == "ModA");
            ++base_count;
        }
    }
    BOOST_TEST(base_count == 2);

    monomer_db.resetMonomerDefinitions();
}

static const RDKit::Atom* find_atom_by_res_name(const RDKit::ROMol& mol,
                                                std::string_view res_name)
{
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        const auto* atom = mol.getAtomWithIdx(i);
        if (get_monomer_res_name(atom) == res_name) {
            return atom;
        }
    }
    return nullptr;
}

/**
 * `mutateMonomerRequested` from the menu must reach `mutateMonomers`
 * with the right MonomerType — else the type filter silently no-ops.
 * AA path covered here; NA paths in the next two cases.
 */
BOOST_AUTO_TEST_CASE(test_mutateMonomerRequested_signal_mutates_peptide)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{A}$$$$V2.0");

    const auto* mol = sk.m_mol_model->getMol();
    BOOST_REQUIRE(mol->getNumAtoms() == 1u);
    const auto* a_atom = mol->getAtomWithIdx(0);
    BOOST_REQUIRE(get_monomer_res_name(a_atom) == "A");

    emit sk.m_monomer_context_menu->mutateMonomerRequested({{{a_atom}, "C"}},
                                                           QString());

    const auto* mol_after = sk.m_mol_model->getMol();
    BOOST_TEST(get_monomer_res_name(mol_after->getAtomWithIdx(0)) == "C");
}

/**
 * Mutate Residue must ask before replacing a cysteine whose R3 is bound.
 * Cancel preserves the structure; accepting removes the connection and mutates
 * the residue in one undo step.
 */
BOOST_AUTO_TEST_CASE(test_mutate_residue_warns_before_removing_connection)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString(
        "PEPTIDE1{C}|PEPTIDE2{C}$PEPTIDE1,PEPTIDE2,1:R3-1:R3$$$V2.0");
    BOOST_REQUIRE(sk.m_mol_model->getMol()->getNumAtoms() == 2u);
    BOOST_REQUIRE(sk.m_mol_model->getMol()->getNumBonds() == 1u);
    const auto undo_index = sk.m_undo_stack->index();
    const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(0);
    auto* menu = sk.m_monomer_context_menu;
    menu->setContextItems({atom}, {}, {}, {}, {}, atom);

    QAction* mutate = nullptr;
    for (auto* action : menu->actions()) {
        if (action->text() == "Mutate Residue") {
            mutate = action;
            break;
        }
    }
    BOOST_REQUIRE(mutate != nullptr);
    QAction* alanine = nullptr;
    for (auto* action : mutate->menu()->actions()) {
        if (action->text() == "Alanine (A)") {
            alanine = action;
            break;
        }
    }
    BOOST_REQUIRE(alanine != nullptr);
    QAction* leaf = alanine->menu()->actions().front();
    BOOST_TEST(leaf->text() == "A");

    leaf->trigger();
    auto find_warning = [&sk]() -> MessageBoxDialog* {
        for (auto* dialog : sk.findChildren<MessageBoxDialog*>()) {
            if (dialog->windowTitle() == "Remove Bound Connections?") {
                return dialog;
            }
        }
        return nullptr;
    };
    auto* warning = find_warning();
    BOOST_REQUIRE(warning != nullptr);
    auto* text = warning->findChild<QTextEdit*>("text_edit");
    BOOST_REQUIRE(text != nullptr);
    BOOST_TEST(text->toPlainText() ==
               "R3 has been removed from this monomer but is currently bound. "
               "Continuing will remove this connection.");
    auto* buttons = warning->findChild<QDialogButtonBox*>("button_box");
    BOOST_REQUIRE(buttons != nullptr);
    buttons->button(QDialogButtonBox::Cancel)->click();
    BOOST_TEST(sk.m_mol_model->getMol()->getNumBonds() == 1u);
    BOOST_TEST(get_monomer_res_name(
                   sk.m_mol_model->getMol()->getAtomWithIdx(0)) == "C");
    BOOST_TEST(sk.m_undo_stack->index() == undo_index);
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);

    leaf->trigger();
    warning = find_warning();
    BOOST_REQUIRE(warning != nullptr);
    buttons = warning->findChild<QDialogButtonBox*>("button_box");
    BOOST_REQUIRE(buttons != nullptr);
    buttons->button(QDialogButtonBox::Ok)->click();
    const auto* mutated = sk.m_mol_model->getMol();
    BOOST_TEST(mutated->getNumBonds() == 0u);
    BOOST_TEST(get_monomer_res_name(mutated->getAtomWithIdx(0)) == "A");
    BOOST_TEST(sk.m_undo_stack->index() == undo_index + 1);

    sk.m_undo_stack->undo();
    const auto* restored = sk.m_mol_model->getMol();
    BOOST_TEST(restored->getNumBonds() == 1u);
    BOOST_TEST(get_monomer_res_name(restored->getAtomWithIdx(0)) == "C");
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
}

/** A replacement with the same bound attachment point keeps its connection. */
BOOST_AUTO_TEST_CASE(test_mutate_residue_preserves_compatible_connection)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString(
        "PEPTIDE1{C}|PEPTIDE2{C}$PEPTIDE1,PEPTIDE2,1:R3-1:R3$$$V2.0");
    const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(0);

    emit sk.m_monomer_context_menu->mutateMonomerRequested({{{atom}, "K"}},
                                                           QString());

    const auto* mutated = sk.m_mol_model->getMol();
    BOOST_TEST(mutated->getNumBonds() == 1u);
    BOOST_TEST(get_monomer_res_name(mutated->getAtomWithIdx(0)) == "K");
    for (auto* dialog : sk.findChildren<MessageBoxDialog*>()) {
        BOOST_TEST(dialog->windowTitle() != "Remove Bound Connections?");
    }
}

/** A batch mutation warns once and removes a shared connection once. */
BOOST_AUTO_TEST_CASE(test_mutate_residue_batch_warns_for_bound_points)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString(
        "PEPTIDE1{C}|PEPTIDE2{C}$PEPTIDE1,PEPTIDE2,1:R3-1:R3$$$V2.0");
    const auto* mol = sk.m_mol_model->getMol();
    const auto undo_index = sk.m_undo_stack->index();
    emit sk.m_monomer_context_menu->mutateMonomerRequested(
        {{{mol->getAtomWithIdx(0), mol->getAtomWithIdx(1)}, "A"}}, QString());

    MessageBoxDialog* warning = nullptr;
    for (auto* dialog : sk.findChildren<MessageBoxDialog*>()) {
        if (dialog->windowTitle() == "Remove Bound Connections?") {
            warning = dialog;
        }
    }
    BOOST_REQUIRE(warning != nullptr);
    auto* text = warning->findChild<QTextEdit*>("text_edit");
    BOOST_REQUIRE(text != nullptr);
    BOOST_TEST(text->toPlainText().contains("selected replacement monomers"));
    BOOST_TEST(sk.m_mol_model->getMol()->getNumBonds() == 1u);
    auto* buttons = warning->findChild<QDialogButtonBox*>("button_box");
    BOOST_REQUIRE(buttons != nullptr);
    buttons->button(QDialogButtonBox::Ok)->click();

    mol = sk.m_mol_model->getMol();
    BOOST_TEST(mol->getNumBonds() == 0u);
    BOOST_TEST(get_monomer_res_name(mol->getAtomWithIdx(0)) == "A");
    BOOST_TEST(get_monomer_res_name(mol->getAtomWithIdx(1)) == "A");
    BOOST_TEST(sk.m_undo_stack->index() == undo_index + 1);
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
}

/**
 * NA base mutation — regression guard against the handler hard-coding
 * MonomerType::PEPTIDE.
 */
BOOST_AUTO_TEST_CASE(test_mutateMonomerRequested_signal_mutates_na_base)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("RNA1{R(A)P}$$$$V2.0");

    const auto* mol = sk.m_mol_model->getMol();
    const auto* base_atom = find_atom_by_res_name(*mol, "A");
    BOOST_REQUIRE(base_atom != nullptr);
    BOOST_REQUIRE(get_monomer_type(base_atom) == MonomerType::NA_BASE);

    emit sk.m_monomer_context_menu->mutateMonomerRequested({{{base_atom}, "T"}},
                                                           QString());

    const auto* mol_after = sk.m_mol_model->getMol();
    // Base must now be T; sugar and phosphate untouched.
    BOOST_TEST(find_atom_by_res_name(*mol_after, "T") != nullptr);
    BOOST_TEST(find_atom_by_res_name(*mol_after, "A") == nullptr);
    BOOST_TEST(find_atom_by_res_name(*mol_after, "R") != nullptr);
    BOOST_TEST(find_atom_by_res_name(*mol_after, "P") != nullptr);
}

/**
 * NA sugar R→dR mutation — third branch of the dispatch matrix.
 */
BOOST_AUTO_TEST_CASE(test_mutateMonomerRequested_signal_mutates_na_sugar)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("RNA1{R(A)P}$$$$V2.0");

    const auto* mol = sk.m_mol_model->getMol();
    const auto* sugar_atom = find_atom_by_res_name(*mol, "R");
    BOOST_REQUIRE(sugar_atom != nullptr);
    BOOST_REQUIRE(get_monomer_type(sugar_atom) == MonomerType::NA_SUGAR);

    emit sk.m_monomer_context_menu->mutateMonomerRequested(
        {{{sugar_atom}, "dR"}}, "Change R to dR");

    const auto* mol_after = sk.m_mol_model->getMol();
    BOOST_TEST(find_atom_by_res_name(*mol_after, "dR") != nullptr);
    BOOST_TEST(find_atom_by_res_name(*mol_after, "R") == nullptr);
    BOOST_TEST(find_atom_by_res_name(*mol_after, "A") != nullptr);
    BOOST_TEST(find_atom_by_res_name(*mol_after, "P") != nullptr);
}

/**
 * Edit Structure opens a CustomMonomerDialog and mutates the selected monomer
 * with the accepted SMILES using its existing monomer type.
 */
BOOST_AUTO_TEST_CASE(test_edit_structure_dialog_mutates_selected_monomer)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{A}$$$$V2.0");

    const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(0);
    sk.m_monomer_context_menu->setContextItems({atom}, {}, {}, {}, {}, atom);
    QAction* edit_structure = nullptr;
    for (auto* action : sk.m_monomer_context_menu->actions()) {
        if (action->text() == "Edit Structure...") {
            edit_structure = action;
            break;
        }
    }
    BOOST_REQUIRE(edit_structure != nullptr);
    edit_structure->trigger();
    QCoreApplication::processEvents();

    auto* dialog = sk.findChild<CustomMonomerDialog*>();
    BOOST_REQUIRE(dialog != nullptr);
    auto* dialog_sketcher = dialog->findChild<SketcherWidget*>();
    BOOST_REQUIRE(dialog_sketcher != nullptr);
    dialog_sketcher->clear();
    dialog_sketcher->addFromString("CC", Format::EXTENDED_SMILES);
    dialog->accept();
    QCoreApplication::processEvents();

    const auto* mutated_atom = sk.m_mol_model->getMol()->getAtomWithIdx(0);
    BOOST_TEST(mutated_atom->getProp<std::string>(ATOM_LABEL) == "CC");
    BOOST_TEST(mutated_atom->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(schrodinger::rdkit_extensions::getChainType(*mutated_atom) ==
               ChainType::PEPTIDE);
}

/**
 * Opening the Custom Monomer Dialog and not changing anything must not modify
 * the atomistic SMILES of the entire molecule and must preserve the chemistry
 * of bound leaving groups.
 */
BOOST_AUTO_TEST_CASE(test_edit_structure_dialog_preserves_peptide_connectivity)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{A.A.A}$$$$V2.0");
    const auto original_smiles = sk.getString(Format::SMILES);

    // Both attachment points of the middle alanine are bound, so expansion
    // should remove both leaving groups before and after the edit.
    const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(1);
    emit sk.m_monomer_context_menu->editStructureRequested(atom);
    auto* dialog = sk.findChild<CustomMonomerDialog*>();
    BOOST_REQUIRE(dialog != nullptr);
    dialog->accept();

    BOOST_TEST(sk.getString(Format::SMILES) == original_smiles);
    const auto* edited_middle = sk.m_mol_model->getMol()->getAtomWithIdx(1);
    BOOST_TEST(edited_middle->getProp<std::string>(ATOM_LABEL) == "A");
    BOOST_TEST(!edited_middle->getProp<bool>(SMILES_MONOMER));
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
}

BOOST_AUTO_TEST_CASE(
    test_custom_monomer_acceptance_mutates_selection_to_db_name)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{G.G}$$$$V2.0");
    sk.m_mol_model->selectAll();
    BOOST_REQUIRE(sk.m_sketcher_model->hasActiveSelection());
    const auto undo_index = sk.m_undo_stack->index();
    const auto draw_tool = sk.m_sketcher_model->getDrawTool();
    auto* tools = sk.findChild<QWidget*>("monomeric_wdg");
    BOOST_REQUIRE(tools != nullptr);
    accept_custom_monomer(*tools, "[1*]N[C@@H](C)C(=O)[2*]",
                          ChainType::PEPTIDE);
    for (const auto* atom : sk.m_mol_model->getMol()->atoms()) {
        BOOST_TEST(atom->getProp<std::string>(ATOM_LABEL) == "A");
        BOOST_TEST(!atom->getProp<bool>(SMILES_MONOMER));
    }
    BOOST_TEST(sk.m_mol_model->getMol()->getNumBonds() == 1u);
    BOOST_CHECK(sk.m_sketcher_model->getDrawTool() == draw_tool);
    BOOST_TEST(sk.m_undo_stack->index() == undo_index + 1);
    sk.m_undo_stack->undo();
    BOOST_TEST(sk.getString(Format::HELM) == "PEPTIDE1{G.G}$$$$V2.0");
}

/**
 * @return the ATOM_LABEL of every atom in the given molecule, in atom order
 */
static std::vector<std::string> get_atom_labels(const RDKit::ROMol& mol)
{
    std::vector<std::string> labels;
    for (const auto* atom : mol.atoms()) {
        labels.push_back(atom->getProp<std::string>(ATOM_LABEL));
    }
    return labels;
}

/**
 * Accepting a custom RNA structure while a sugar, a base, and a phosphate are
 * selected. Note that this test documents the existing behavior, which may
 * change once nucleic acid SMILES monomers are categorized (which will be
 * handled in a separate case):
 *  - A structure without an equivalent database monomer goes through the
 *    CUSTOM_MONOMER model key, which treats every RNA SMILES monomer as a base,
 *    so only the selected base is mutated.
 *  - A structure that matches a database monomer is activated as that monomer
 *    (see MonomerToolWidget::activateMonomerTool), so only the selected
 *    monomers of the matched monomer's type are mutated. For example, matching
 *    dR mutates the sugar, not the base.
 */
BOOST_AUTO_TEST_CASE(test_custom_rna_monomer_acceptance_mutates_selection)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* tools = sk.findChild<QWidget*>("monomeric_wdg");
    BOOST_REQUIRE(tools != nullptr);
    const auto import_and_select_all = [&sk]() {
        sk.clear();
        sk.addFromString("RNA1{R(A)P}$$$$V2.0");
        BOOST_REQUIRE(get_atom_labels(*sk.m_mol_model->getMol()) ==
                      (std::vector<std::string>{"R", "A", "P"}));
        sk.m_mol_model->selectAll();
        BOOST_REQUIRE(sk.m_sketcher_model->hasActiveSelection());
    };

    // a structure that isn't in the monomer database only mutates the base
    import_and_select_all();
    const std::string custom_smiles = "[1*]c1ccccc1";
    BOOST_REQUIRE(!schrodinger::rdkit_extensions::MonomerDatabase::instance()
                       .findMonomerBySmiles(custom_smiles, ChainType::RNA)
                       .has_value());
    accept_custom_monomer(*tools, custom_smiles, ChainType::RNA);
    const auto* mol = sk.m_mol_model->getMol();
    BOOST_TEST(get_atom_labels(*mol) ==
                   (std::vector<std::string>{"R", custom_smiles, "P"}),
               boost::test_tools::per_element());
    BOOST_TEST(!mol->getAtomWithIdx(0)->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(mol->getAtomWithIdx(1)->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(!mol->getAtomWithIdx(2)->getProp<bool>(SMILES_MONOMER));

    // a structure that matches dR only mutates the sugar
    import_and_select_all();
    const auto dr_smiles =
        schrodinger::rdkit_extensions::MonomerDatabase::instance()
            .getMonomerSmiles("dR", ChainType::RNA);
    BOOST_REQUIRE(dr_smiles.has_value());
    accept_custom_monomer(*tools, *dr_smiles, ChainType::RNA);
    mol = sk.m_mol_model->getMol();
    BOOST_TEST(get_atom_labels(*mol) ==
                   (std::vector<std::string>{"dR", "A", "P"}),
               boost::test_tools::per_element());
    for (const auto* atom : mol->atoms()) {
        BOOST_TEST(!atom->getProp<bool>(SMILES_MONOMER));
    }
}

/**
 * Importing HELM with inline SMILES that are equivalent to a monomer from the
 * monomer database shows that database monomer instead. Inline SMILES without
 * an equivalent database monomer are kept as SMILES monomers.
 */
BOOST_DATA_TEST_CASE(test_import_helm_replaces_smiles_monomers_with_db_monomers,
                     boost::unit_test::data::make({Format::HELM,
                                                   Format::AUTO_DETECT}),
                     format)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("PEPTIDE1{[*N[C@@H](C)C(=O)* |$_R1;;;;;;_R2$|].G.[C(=O)["
                     "C@H](C)N([*:1])C]}$$$$V2.0",
                     format);
    BOOST_TEST(sk.getString(Format::HELM) ==
               "PEPTIDE1{A.G.[C(=O)[C@H](C)N([*:1])C]}$$$$V2.0");
    const auto* mol = sk.m_mol_model->getMol();
    BOOST_TEST(!mol->getAtomWithIdx(0)->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(mol->getAtomWithIdx(2)->getProp<bool>(SMILES_MONOMER));
}

/**
 * HELM pasted into the Paste in Text dialog is added to the canvas with inline
 * SMILES monomers replaced by their equivalent database monomers
 */
BOOST_AUTO_TEST_CASE(
    test_paste_in_text_dialog_replaces_smiles_monomers_with_db_monomers)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto* top_bar = sk.findChild<SketcherTopBar*>();
    BOOST_REQUIRE(top_bar != nullptr);
    QAction* paste_in_text_action = nullptr;
    for (auto* action : top_bar->findChildren<QAction*>()) {
        if (action->text() == "Paste in Text...") {
            paste_in_text_action = action;
        }
    }
    BOOST_REQUIRE(paste_in_text_action != nullptr);
    paste_in_text_action->trigger();
    // the action is connected to the top bar using a queued connection
    QCoreApplication::processEvents();
    auto* dialog = top_bar->findChild<PasteInTextDialog*>();
    BOOST_REQUIRE(dialog != nullptr);
    auto* text_edit = dialog->findChild<QPlainTextEdit*>("structure_text_edit");
    BOOST_REQUIRE(text_edit != nullptr);
    text_edit->setPlainText("PEPTIDE1{[*N[C@@H](C)C(=O)* |$_R1;;;;;;_R2$|].G."
                            "[C(=O)[C@H](C)N([*:1])C]}$$$$V2.0");
    dialog->accept();
    BOOST_TEST(sk.getString(Format::HELM) ==
               "PEPTIDE1{A.G.[C(=O)[C@H](C)N([*:1])C]}$$$$V2.0");
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
}

/**
 * Changing only a natural analog updates the displayed color without
 * modifying the molecule or its undo history.
 */
BOOST_AUTO_TEST_CASE(test_database_change_refreshes_natural_analog_colors)
{
    ResetMonomerDatabase reset_db;
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto load = [](const char* analog) {
        load_custom_monomers(fmt::format(R"json([
            {{"symbol":"TestPep", "polymer_type":"PEPTIDE", "natural_analog":"{}",
              "smiles":"CCC", "name":"test peptide", "monomer_type":"Backbone",
              "author":"test"}},
            {{"symbol":"TestBase", "polymer_type":"RNA", "natural_analog":"{}",
              "smiles":"CCCC", "name":"test base", "monomer_type":"Branch",
              "author":"test"}}
        ])json",
                                         analog, analog),
                             2);
    };
    load("A");
    sk.addFromString("PEPTIDE1{[TestPep]}|RNA1{R([TestBase])P}$$$$V2.0",
                     Format::HELM);
    const auto undo_count = sk.m_undo_stack->count();
    QSignalSpy changed(&sk, &SketcherWidget::moleculeChanged);
    auto has_color = [&](unsigned int idx, const QColor& color) {
        const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(idx);
        const auto* item = sk.m_scene->getGraphicsItemForAtom(atom);
        QImage image(96, 96, QImage::Format_RGB32);
        image.fill(Qt::white);
        QPainter painter(&image);
        sk.m_scene->render(&painter, {}, item->sceneBoundingRect());
        painter.end();
        for (int y = 0; y < image.height(); ++y) {
            for (int x = 0; x < image.width(); ++x) {
                if (image.pixelColor(x, y) == color) {
                    return true;
                }
            }
        }
        return false;
    };
    BOOST_TEST(has_color(0, AMINO_ACID_COLOR_BY_RES_NAME.at("A")));
    BOOST_TEST(has_color(2, NUCLEIC_ACID_COLOR_BY_RES_NAME.at("A")));
    load("C");
    BOOST_TEST(has_color(0, AMINO_ACID_COLOR_BY_RES_NAME.at("C")));
    BOOST_TEST(has_color(2, NUCLEIC_ACID_COLOR_BY_RES_NAME.at("C")));
    BOOST_TEST(changed.isEmpty());
    BOOST_TEST(sk.m_undo_stack->count() == undo_count);
}

/**
 * Updating the monomer database updates the affected monomers on the canvas.
 * The update itself does not add or remove undo commands.
 */
BOOST_AUTO_TEST_CASE(test_monomer_database_update_updates_monomers)
{
    ResetMonomerDatabase reset_db;
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    load_custom_monomers(OLD_CUSTOM_MONOMERS_JSON, 5);
    const auto removed_smiles = db.getMonomerSmiles("Removed", ChainType::CHEM);
    BOOST_REQUIRE(removed_smiles.has_value());
    sk.addFromString(std::string(MONOMER_DATABASE_UPDATE_HELM), Format::HELM);
    const auto original_labels = get_atom_labels(*sk.m_mol_model->getMol());
    BOOST_REQUIRE_EQUAL(original_labels.size(), 8u);
    auto has_smiles_tool_tip = [&](unsigned int idx) {
        const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(idx);
        const auto* item = sk.m_scene->getGraphicsItemForAtom(atom);
        // The tool tip is generated lazily when it's first shown, so simulate
        // a hover before reading it.
        QGraphicsSceneHelpEvent event(QEvent::GraphicsSceneHelp);
        event.setScenePos(item->scenePos());
        QCoreApplication::sendEvent(sk.m_scene, &event);
        // Only SMILES monomers have an image without accompanying text.
        const auto tool_tip = item->toolTip();
        return tool_tip.startsWith("<img") &&
               tool_tip.contains("image/svg+xml");
    };
    BOOST_TEST(!has_smiles_tool_tip(2));
    BOOST_TEST(has_smiles_tool_tip(4));
    const auto undo_count = sk.m_undo_stack->count();
    BOOST_REQUIRE(undo_count > 0);
    QSignalSpy molecule_changed(&sk, &SketcherWidget::moleculeChanged);

    // adding a monomer that doesn't affect the canvas leaves the canvas and
    // the undo stack alone
    const auto insert_result = db.insertMonomersFromJson(R"json([
        {
          "symbol":"Unused", "polymer_type":"CHEM", "natural_analog":"",
          "smiles":"[*:1]CCCC(I)(I)CCC[*:2]", "name":"Unused",
          "monomer_type":"Undefined", "author":"test"
        }
    ])json");
    BOOST_REQUIRE(insert_result.second.empty());
    BOOST_TEST(get_atom_labels(*sk.m_mol_model->getMol()) == original_labels,
               boost::test_tools::per_element());
    BOOST_TEST(sk.m_undo_stack->count() == undo_count);
    BOOST_TEST(molecule_changed.count() == 0);

    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    BOOST_TEST(has_smiles_tool_tip(2));
    BOOST_TEST(!has_smiles_tool_tip(4));
    const auto* mol = sk.m_mol_model->getMol();
    BOOST_TEST(
        get_atom_labels(*mol) ==
            (std::vector<std::string>{"Moved2", "Reused2", *removed_smiles,
                                      "Same", "Inline", "MyAla", "A", "MyAla"}),
        boost::test_tools::per_element());
    for (const auto* atom : mol->atoms()) {
        BOOST_TEST(atom->getProp<bool>(SMILES_MONOMER) ==
                   (atom->getIdx() == 2));
    }
    BOOST_TEST(sk.m_undo_stack->count() == undo_count);
    BOOST_TEST(molecule_changed.count() == 1);
    const auto updated = sk.getString(Format::HELM);
    sk.m_undo_stack->undo();
    BOOST_TEST(sk.isEmpty());
    sk.m_undo_stack->redo();
    BOOST_TEST(sk.getString(Format::HELM) == updated);
}

/**
 * Check that the only monomer on the canvas is the expected inline SMILES.
 */
static void check_single_inline_monomer(const RDKit::ROMol& mol,
                                        const std::string& smiles)
{
    BOOST_REQUIRE_EQUAL(mol.getNumAtoms(), 1u);
    const auto* atom = mol.getAtomWithIdx(0);
    BOOST_TEST(atom->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(atom->getProp<std::string>(ATOM_LABEL) == smiles);
}

/**
 * A database update from a worker thread leaves the molecule untouched until
 * the GUI thread processes the notification.
 */
BOOST_AUTO_TEST_CASE(test_monomer_database_update_from_worker_thread)
{
    ResetMonomerDatabase reset_db;
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    load_custom_monomers(OLD_CUSTOM_MONOMERS_JSON, 5);
    auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    const auto smiles = db.getMonomerSmiles("Removed", ChainType::CHEM).value();
    sk.addFromString("CHEM1{[Removed]}$$$$V2.0", Format::HELM);

    // Wait without processing events so the GUI can't access the database
    // during the reset.
    std::thread worker([&db]() { db.resetMonomerDefinitions(); });
    worker.join();
    BOOST_TEST(get_atom_labels(*sk.m_mol_model->getMol()) ==
                   std::vector<std::string>{"Removed"},
               boost::test_tools::per_element());
    QCoreApplication::processEvents();
    check_single_inline_monomer(*sk.m_mol_model->getMol(), smiles);
}

/**
 * A second database change must preserve the original structure even when
 * there was no intervening edit to populate the new dictionary. Exercise
 * both a rename and an update that leaves the canvas unchanged.
 */
BOOST_DATA_TEST_CASE(
    test_consecutive_monomer_database_updates,
    boost::unit_test::data::make({std::make_tuple("Reused", "Reused2"),
                                  std::make_tuple("Same", "Same")}),
    original, updated)
{
    ResetMonomerDatabase reset_db;
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    load_custom_monomers(OLD_CUSTOM_MONOMERS_JSON, 5);
    const auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    const auto smiles = db.getMonomerSmiles(original, ChainType::CHEM).value();
    sk.addFromString(std::string("CHEM1{[") + original + "]}$$$$V2.0",
                     Format::HELM);
    const auto index = sk.m_undo_stack->index();
    QSignalSpy changed(&sk, &SketcherWidget::moleculeChanged);
    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    BOOST_TEST(sk.getString(Format::HELM) ==
               std::string("CHEM1{[") + updated + "]}$$$$V2.0");
    BOOST_TEST(changed.size() ==
               (std::string_view(original) == updated ? 0 : 1));
    load_custom_monomers("[]", 0);
    check_single_inline_monomer(*sk.m_mol_model->getMol(), smiles);
    BOOST_TEST(sk.m_undo_stack->index() == index);
}

/**
 * Snapshots from different revisions can use the same symbol for different
 * structures. A later reset must recover the right SMILES for each one.
 */
BOOST_AUTO_TEST_CASE(test_database_change_reused_symbol_in_history)
{
    ResetMonomerDatabase reset_db;
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    const auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    auto add_reused = [&]() {
        sk.addFromString("CHEM1{[Reused]}$$$$V2.0", Format::HELM);
        return db.getMonomerSmiles("Reused", ChainType::CHEM).value();
    };
    load_custom_monomers(OLD_CUSTOM_MONOMERS_JSON, 5);
    const auto first = add_reused();
    sk.clear();
    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    const auto second = add_reused();
    BOOST_REQUIRE_NE(first, second);
    load_custom_monomers("[]", 0);
    check_single_inline_monomer(*sk.m_mol_model->getMol(), second);
    sk.m_undo_stack->undo();
    sk.m_undo_stack->undo();
    check_single_inline_monomer(*sk.m_mol_model->getMol(), first);
    sk.m_undo_stack->redo();
    sk.m_undo_stack->redo();
    check_single_inline_monomer(*sk.m_mol_model->getMol(), second);
}

/**
 * Reconcile both sides of the undo stack, even when the current canvas is
 * empty and the symbol has been reassigned since the snapshot was taken.
 */
BOOST_AUTO_TEST_CASE(test_database_change_with_undo_and_redo)
{
    ResetMonomerDatabase reset_db;
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    load_custom_monomers(OLD_CUSTOM_MONOMERS_JSON, 5);
    const auto& db = schrodinger::rdkit_extensions::MonomerDatabase::instance();
    const auto reused = db.getMonomerSmiles("Reused", ChainType::CHEM).value();
    const auto moved = db.getMonomerSmiles("Moved", ChainType::CHEM).value();
    sk.addFromString("CHEM1{[Reused]}$$$$V2.0", Format::HELM);
    sk.clear();
    sk.addFromString("CHEM1{[Moved]}$$$$V2.0", Format::HELM);
    auto* stack = sk.m_undo_stack;
    stack->undo();
    BOOST_REQUIRE(sk.isEmpty());
    const auto index = stack->index();
    const auto count = stack->count();
    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    BOOST_TEST(stack->index() == index);
    BOOST_TEST(stack->count() == count);
    stack->undo();
    BOOST_TEST(sk.getString(Format::HELM) == "CHEM1{[Reused2]}$$$$V2.0");
    // Immediately after undo, the new dictionary must know Reused2.
    load_custom_monomers("[]", 0);
    check_single_inline_monomer(*sk.m_mol_model->getMol(), reused);
    BOOST_TEST(stack->count() == count);
    stack->redo();
    BOOST_TEST(sk.isEmpty());
    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    stack->redo();
    BOOST_TEST(sk.getString(Format::HELM) == "CHEM1{[Moved2]}$$$$V2.0");
    // Immediately after redo, the new dictionary must know Moved2.
    load_custom_monomers("[]", 0);
    check_single_inline_monomer(*sk.m_mol_model->getMol(), moved);
    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    stack->undo();
    stack->undo();
    BOOST_TEST(sk.getString(Format::HELM) == "CHEM1{[Reused2]}$$$$V2.0");
}

/**
 * Converting back to monomeric after a database change must not restore
 * monomers whose symbols now name a different structure.
 */
BOOST_AUTO_TEST_CASE(test_database_change_after_conversion_to_atomistic)
{
    ResetMonomerDatabase reset_db;
    auto& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    load_custom_monomers(OLD_CUSTOM_MONOMERS_JSON, 5);
    sk.addFromString("CHEM1{[Reused]}$$$$V2.0", Format::HELM);
    auto* model = sk.m_mol_model;
    model->convertBetweenAtomisticAndMonomeric();
    BOOST_REQUIRE(!model->isMonomeric());
    const auto atomistic = sk.getString(Format::SMILES);
    load_custom_monomers(NEW_CUSTOM_MONOMERS_JSON, 6);
    model->convertBetweenAtomisticAndMonomeric();
    BOOST_TEST(sk.getString(Format::HELM) == "CHEM1{[Reused2]}$$$$V2.0");
    model->convertBetweenAtomisticAndMonomeric();
    BOOST_TEST(sk.getString(Format::SMILES) == atomistic);
}

/**
 * Monomers without a database structure can still be edited. The editor opens
 * with the existing polymer type selected and an empty drawing area.
 */
BOOST_DATA_TEST_CASE(
    test_edit_structure_dialog_is_blank_for_unknown_monomer,
    boost::unit_test::data::make({std::make_tuple("PEPTIDE1{X}$$$$V2.0", "X"),
                                  std::make_tuple("RNA1{R(N)P}$$$$V2.0", "N")}),
    helm, monomer_name)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString(helm);

    const auto* atom =
        find_atom_by_res_name(*sk.m_mol_model->getMol(), monomer_name);
    BOOST_REQUIRE(atom != nullptr);
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
    const auto dialog_count_before =
        sk.findChildren<CustomMonomerDialog*>().size();

    emit sk.m_monomer_context_menu->editStructureRequested(atom);
    QCoreApplication::processEvents();

    const auto dialogs = sk.findChildren<CustomMonomerDialog*>();
    BOOST_REQUIRE(dialogs.size() == dialog_count_before + 1);
    auto* dialog = dialogs.back();
    auto* dialog_sketcher = dialog->findChild<SketcherWidget*>();
    BOOST_REQUIRE(dialog_sketcher != nullptr);
    BOOST_TEST(dialog_sketcher->isEmpty());
    dialog->reject();
    QCoreApplication::sendPostedEvents(nullptr, QEvent::DeferredDelete);
}

/**
 * Removing a bound attachment point through Edit Structure warns first, then
 * removes the connection and mutates the monomer as a single undo step.
 */
BOOST_AUTO_TEST_CASE(
    test_edit_structure_dialog_removes_missing_attachment_point_connection)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString(
        "PEPTIDE1{C}|PEPTIDE2{C}$PEPTIDE1,PEPTIDE2,1:R3-1:R3$$$V2.0");
    const auto undo_index_before_edit = sk.m_undo_stack->index();

    const auto* atom = sk.m_mol_model->getMol()->getAtomWithIdx(0);
    sk.m_monomer_context_menu->setContextItems({atom}, {}, {}, {}, {}, atom);
    QAction* edit_structure = nullptr;
    for (auto* action : sk.m_monomer_context_menu->actions()) {
        if (action->text() == "Edit Structure...") {
            edit_structure = action;
            break;
        }
    }
    BOOST_REQUIRE(edit_structure != nullptr);
    edit_structure->trigger();
    QCoreApplication::processEvents();

    auto* dialog = sk.findChild<CustomMonomerDialog*>();
    BOOST_REQUIRE(dialog != nullptr);
    auto* dialog_sketcher = dialog->findChild<SketcherWidget*>();
    BOOST_REQUIRE(dialog_sketcher != nullptr);
    dialog_sketcher->clear();
    dialog_sketcher->addFromString("*N[C@@H](C)C(=O)O* |$_R1;;;;;;;_R2$|",
                                   Format::EXTENDED_SMILES);
    dialog->accept();

    auto* warning_dialog = dialog->findChild<MessageBoxDialog*>();
    BOOST_REQUIRE(warning_dialog != nullptr);
    BOOST_TEST(sk.m_mol_model->getMol()->getNumBonds() == 1u);
    auto* button_box =
        warning_dialog->findChild<QDialogButtonBox*>("button_box");
    BOOST_REQUIRE(button_box != nullptr);
    button_box->button(QDialogButtonBox::Ok)->click();
    QCoreApplication::processEvents();

    const auto* edited_mol = sk.m_mol_model->getMol();
    BOOST_TEST(edited_mol->getNumBonds() == 0u);
    BOOST_TEST(edited_mol->getAtomWithIdx(0)->getProp<bool>(SMILES_MONOMER));
    BOOST_TEST(sk.m_undo_stack->index() == undo_index_before_edit + 1);

    sk.m_undo_stack->undo();

    const auto* restored_mol = sk.m_mol_model->getMol();
    BOOST_TEST(restored_mol->getNumBonds() == 1u);
    BOOST_TEST(get_monomer_res_name(restored_mol->getAtomWithIdx(0)) == "C");
    BOOST_TEST(get_monomer_res_name(restored_mol->getAtomWithIdx(1)) == "C");
    BOOST_TEST(sk.m_undo_stack->index() == undo_index_before_edit);
}

/**
 * Selecting two monomers and the bond between them (e.g. R + A + R-A bond
 * in R(A)P) must route to the monomer menu, not the atomistic selection
 * menu. Regression for the atoms+bonds short-circuit bug.
 */
BOOST_AUTO_TEST_CASE(test_chooseContextMenu_monomer_atoms_with_bond)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    sk.addFromString("RNA1{R(A)P}$$$$V2.0");

    const auto* mol = sk.m_mol_model->getMol();
    const auto* r_atom = find_atom_by_res_name(*mol, "R");
    const auto* a_atom = find_atom_by_res_name(*mol, "A");
    BOOST_REQUIRE(r_atom != nullptr);
    BOOST_REQUIRE(a_atom != nullptr);
    const auto* r_a_bond =
        mol->getBondBetweenAtoms(r_atom->getIdx(), a_atom->getIdx());
    BOOST_REQUIRE(r_a_bond != nullptr);

    auto* menu = sk.chooseContextMenu({r_atom, a_atom}, {r_a_bond}, {}, {}, {},
                                      /*only_attachment_points=*/false);
    BOOST_TEST(menu == sk.m_monomer_context_menu);
}

/**
 * Make sure that SketcherWidget::addTextToMolModel properly prevents the user
 * from adding atomistic or monomeric models when appropriate.
 */
BOOST_AUTO_TEST_CASE(test_addTextToMolModel)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    const std::string MONOMERIC_STRING = "PEPTIDE1{D.E.F.G}$$$$V2.0";
    const std::string ATOMISTIC_STRING = "CCC";

    auto* mono = sk.findChild<QAbstractButton*>("monomeric_btn");
    auto* atom = sk.findChild<QAbstractButton*>("atomistic_btn");
    sk.setInterfaceType(InterfaceType::ATOMISTIC);
    BOOST_TEST(!mono->isEnabled());
    BOOST_CHECK_THROW(sk.addTextToMolModel(MONOMERIC_STRING), std::exception);
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(ATOMISTIC_STRING));
    sk.clear();

    sk.setInterfaceType(InterfaceType::MONOMERIC);
    BOOST_TEST(!atom->isEnabled());
    BOOST_CHECK_THROW(sk.addTextToMolModel(ATOMISTIC_STRING), std::exception);
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(MONOMERIC_STRING));
    sk.clear();

    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(ATOMISTIC_STRING));
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(ATOMISTIC_STRING));
    // we can't add monomers if there are already atoms
    BOOST_CHECK_THROW(sk.addTextToMolModel(MONOMERIC_STRING), std::exception);
    sk.clear();

    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(MONOMERIC_STRING));
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(MONOMERIC_STRING));
    // we can't add atoms if there are already monomers
    BOOST_CHECK_THROW(sk.addTextToMolModel(ATOMISTIC_STRING), std::exception);
}

/**
 * Make sure that we can read in monomeric models that contain additional data
 * in S-groups.
 */
BOOST_AUTO_TEST_CASE(test_addTextToMolModel_monomeric_s_sroups)
{
    TestSketcherWidget& sk = *TestWidgetFixture::get();
    sk.setInterfaceType(InterfaceType::ATOMISTIC_OR_MONOMERIC);

    // extended annotations are dropped when loading HELM
    const std::string HELM_WITH_EXTENDED_ANNOTATION =
        R"(RNA1{R(A)P.R(C)P.R(G)}$$${"my chain":"my annotation"}$V2.0)";
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(HELM_WITH_EXTENDED_ANNOTATION));
    BOOST_TEST(sk.getRDKitMolecule()->getNumAtoms() == 8);
    sk.clear();

    // basic annotations create a COP S-group
    const std::string HELM_WITH_ANNOTATION =
        R"(PEPTIDE1{A.C.D.D.E}"HC"|PEPTIDE2{G.C.S.S.S.P.K.K.V.K}"LC"$$$$V2.0)";
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(HELM_WITH_ANNOTATION));
    BOOST_TEST(sk.getRDKitMolecule()->getNumAtoms() == 15);
    sk.clear();

    // FASTA strings also create a COP S-group
    const std::string FASTA = ">foo\nAAA";
    BOOST_CHECK_NO_THROW(sk.addTextToMolModel(FASTA));
    BOOST_TEST(sk.getRDKitMolecule()->getNumAtoms() == 3);
}
