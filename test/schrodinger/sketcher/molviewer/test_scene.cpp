#define BOOST_TEST_MODULE Test_Sketcher

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include <rdkit/GraphMol/Depictor/RDDepictor.h>
#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <QCoreApplication>
#include <QFile>
#include <QGraphicsSceneDragDropEvent>
#include <QGraphicsSceneHelpEvent>
#include <QJsonDocument>
#include <QJsonObject>
#include <QMimeData>
#include <QRectF>
#include <QSignalSpy>
#include <QTemporaryDir>
#include <QUrl>
#include <QWidget>

#include "../monomer_database_test_helpers.h"
#include "../test_common.h"
#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/sketcher/dialog/message_box_dialog.h"
#include "schrodinger/sketcher/molviewer/abstract_monomer_item.h"
#include "schrodinger/sketcher/molviewer/atom_item.h"
#include "schrodinger/sketcher/molviewer/bond_item.h"
#include "schrodinger/sketcher/molviewer/constants.h"
#include "schrodinger/sketcher/molviewer/scene.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);

using schrodinger::rdkit_extensions::Format;

namespace schrodinger
{
namespace sketcher
{

/**
 * Wide branch labels must not overlap any other monomer after HELM import,
 * redraw, or repeated cleanup, including near the intrachain connection. The
 * branched peptide backbone is predominantly vertical, with horizontal
 * branches. Changes in coordinate generation may trigger the orientation sanity
 * check to fail, which doesn't necessarily indicate a bug: the HELM string may
 * need updating if it no longer produces a vertical branched chain.
 */
BOOST_AUTO_TEST_CASE(test_long_label_branched_peptide_has_no_overlaps)
{
    struct ResetDatabase {
        ~ResetDatabase()
        {
            rdkit_extensions::MonomerDatabase::instance()
                .resetMonomerDefinitions();
        }
    } reset_database;
    auto& db = rdkit_extensions::MonomerDatabase::instance();
    const auto loaded = db.loadMonomersFromJson(
        read_testfile("../wasm/e2e/fixtures/chembl_monomers_no_id.json"));
    BOOST_REQUIRE(loaded.second.empty());

    const auto document = QJsonDocument::fromJson(QByteArray::fromStdString(
        read_testfile("long_label_branched_peptide.json")));
    BOOST_REQUIRE(document.isObject());
    const auto fixture = document.object();
    const auto expected_counts = fixture["monomer_counts"].toObject();
    for (auto it = expected_counts.begin(); it != expected_counts.end(); ++it) {
        BOOST_REQUIRE(db.getMonomerSmiles(it.key().toStdString(),
                                          rdkit_extensions::ChainType::PEPTIDE)
                          .has_value());
    }

    auto scene = TestScene::getScene();
    auto* model = scene->m_mol_model;
    import_mol_text(model, fixture["helm"].toString().toStdString(),
                    Format::HELM);

    const auto check_layout = [&]() {
        QCoreApplication::processEvents();
        const auto* mol = model->getMol();
        BOOST_REQUIRE_EQUAL(mol->getNumAtoms(),
                            fixture["monomer_count"].toInt());
        BOOST_REQUIRE_EQUAL(mol->getNumBonds(), fixture["bond_count"].toInt());
        std::map<std::string, int> counts;
        std::vector<QRectF> bounds;
        for (const auto* atom : mol->atoms()) {
            ++counts[get_monomer_res_name(atom)];
            const auto* item = dynamic_cast<const AbstractMonomerItem*>(
                scene->getGraphicsItemForAtom(atom));
            BOOST_REQUIRE(item != nullptr);
            bounds.push_back(item->sceneBoundingRect());
        }
        BOOST_REQUIRE_EQUAL(counts.size(), expected_counts.size());
        for (auto it = expected_counts.begin(); it != expected_counts.end();
             ++it) {
            BOOST_CHECK_EQUAL(counts[it.key().toStdString()],
                              it.value().toInt());
        }
        unsigned int backbone_bonds = 0;
        unsigned int vertical_backbone_bonds = 0;
        const auto& conf = mol->getConformer();
        for (const auto* bond : mol->bonds()) {
            if (bond->getBeginAtom()->getProp<bool>(BRANCH_MONOMER) ||
                bond->getEndAtom()->getProp<bool>(BRANCH_MONOMER)) {
                continue;
            }
            ++backbone_bonds;
            const auto offset = conf.getAtomPos(bond->getEndAtomIdx()) -
                                conf.getAtomPos(bond->getBeginAtomIdx());
            if (std::abs(offset.x) < 1e-6 && std::abs(offset.y) > 1e-6) {
                ++vertical_backbone_bonds;
            }
        }
        // The terminal ring also contributes nonvertical backbone bonds.
        BOOST_REQUIRE_MESSAGE(
            vertical_backbone_bonds * 2 > backbone_bonds,
            "Expected a vertical branched peptide backbone, but only "
                << vertical_backbone_bonds << " of " << backbone_bonds
                << " backbone bonds are vertical. This does not necessarily "
                   "indicate a bug: coordinate generation may have changed. "
                   "The HELM string in long_label_branched_peptide.json may "
                   "need updating to produce a vertical branched chain.");
        for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
            for (unsigned int j = i + 1; j < mol->getNumAtoms(); ++j) {
                BOOST_CHECK_MESSAGE(
                    !bounds[i].intersects(bounds[j]),
                    "Overlapping monomers "
                        << i << " ("
                        << get_monomer_res_name(mol->getAtomWithIdx(i))
                        << ") and " << j << " ("
                        << get_monomer_res_name(mol->getAtomWithIdx(j)) << ")");
            }
        }
    };
    BOOST_TEST_CONTEXT("initial import")
    {
        check_layout();
    }
    scene->updateItems(WhatChanged::MOLECULE);
    BOOST_TEST_CONTEXT("redraw")
    {
        check_layout();
    }
    model->selectAll();
    for (int pass = 0; pass < 2; ++pass) {
        model->cleanUpSelection();
        BOOST_TEST_CONTEXT("cleanup pass " << pass)
        {
            check_layout();
        }
    }
}

void count_visible_atoms(const std::shared_ptr<Scene> test_scene,
                         unsigned& num_visible_atoms,
                         unsigned& num_hidden_atoms)
{
    num_visible_atoms = num_hidden_atoms = 0;
    for (auto item : test_scene->items()) {
        if (auto* atom_item = qgraphicsitem_cast<AtomItem*>(item)) {
            if (atom_item->labelIsVisible()) {
                ++num_visible_atoms;
            } else {
                ++num_hidden_atoms;
            }
        }
    }
}

/**
 * Make sure that a monomer's tool tip is generated when the user hovers over
 * it (SKETCH-2903)
 */
BOOST_AUTO_TEST_CASE(test_monomer_tool_tips)
{
    ResetMonomerDatabase reset_database;
    load_custom_monomers(R"([{"symbol": "ttAla", "polymer_type": "PEPTIDE",
        "natural_analog": "A", "smiles": "CC(C)(C)[C@H](N[H:1])C(=O)[OH:2]",
        "name": "Tool tip alanine", "monomer_type": "Backbone",
        "author": "Test"}])",
                         1);
    auto scene = TestScene::getScene();
    import_mol_text(scene->m_mol_model, "PEPTIDE1{A.[dA].[ttAla]}$$$$V2.0",
                    Format::HELM);
    auto get_item = [&scene](const unsigned int atom_idx) {
        const auto* atom =
            scene->m_mol_model->getMol()->getAtomWithIdx(atom_idx);
        auto* item = dynamic_cast<AbstractMonomerItem*>(
            scene->m_atom_to_atom_item.at(atom));
        BOOST_REQUIRE(item != nullptr);
        return item;
    };
    auto hover = [&scene](const QGraphicsItem* item) {
        QGraphicsSceneHelpEvent event(QEvent::GraphicsSceneHelp);
        event.setScenePos(item->scenePos());
        scene->helpEvent(&event);
    };

    // tool tips aren't generated until they're needed
    auto* d_ala_item = get_item(1);
    BOOST_TEST(d_ala_item->toolTip().isEmpty());
    hover(d_ala_item);
    BOOST_TEST(d_ala_item->toolTip().contains("<img"));
    BOOST_TEST(d_ala_item->toolTip().contains("dA: D-Alanine (A analog)"));

    auto* ala_item = get_item(0);
    hover(ala_item);
    BOOST_TEST(ala_item->toolTip().isEmpty());

    auto* tt_ala_item = get_item(2);
    hover(tt_ala_item);
    BOOST_TEST(tt_ala_item->toolTip().contains("<img"));
    BOOST_TEST(
        tt_ala_item->toolTip().contains("ttAla: Tool tip alanine (A analog)"));
}

BOOST_AUTO_TEST_CASE(test_all_atoms_shown)
{
    auto test_scene = TestScene::getScene();
    unsigned num_visible_atoms = 0;
    unsigned num_hidden_atoms = 0;
    import_mol_text(test_scene->m_mol_model, "CCCCC", Format::SMILES);
    auto display_settings(
        *test_scene->m_sketcher_model->getAtomDisplaySettingsPtr());

    // all carbons should be hidden
    display_settings.m_carbon_labels = CarbonLabels::NONE;
    test_scene->m_sketcher_model->setAtomDisplaySettings(display_settings);
    count_visible_atoms(test_scene, num_visible_atoms, num_hidden_atoms);
    BOOST_TEST(num_visible_atoms == 0);
    BOOST_TEST(num_hidden_atoms == 5);
    // only terminal carbons should be visible
    display_settings.m_carbon_labels = CarbonLabels::TERMINAL;
    test_scene->m_sketcher_model->setAtomDisplaySettings(display_settings);
    count_visible_atoms(test_scene, num_visible_atoms, num_hidden_atoms);
    BOOST_TEST(num_visible_atoms == 2);
    BOOST_TEST(num_hidden_atoms == 3);
    // all carbons should be visible
    display_settings.m_carbon_labels = CarbonLabels::ALL;
    test_scene->m_sketcher_model->setAtomDisplaySettings(display_settings);
    count_visible_atoms(test_scene, num_visible_atoms, num_hidden_atoms);
    BOOST_TEST(num_visible_atoms == 5);
    BOOST_TEST(num_hidden_atoms == 0);
}

BOOST_AUTO_TEST_CASE(test_getInteractiveItems)
{
    auto scene = TestScene::getScene();
    auto items = scene->getInteractiveItems();
    BOOST_TEST(items.size() == 0);
    BOOST_TEST(scene->items().size() == 8); // selection and highlighting items

    import_mol_text(scene->m_mol_model, "CC", Format::SMILES);
    items = scene->getInteractiveItems();
    BOOST_TEST(items.size() == 3); // two atoms and a bond
    BOOST_TEST(scene->items().size() == 11);

    scene->m_mol_model->clear();
    items = scene->getInteractiveItems();
    BOOST_TEST(items.size() == 0);
    BOOST_TEST(scene->items().size() == 8);
}

BOOST_AUTO_TEST_CASE(test_item_selection)
{
    auto scene = TestScene::getScene();
    import_mol_text(scene->m_mol_model, "CC", Format::SMILES);

    auto test_selected_items = [](const auto& scene, bool expected) {
        BOOST_TEST(scene->m_selection_highlighting_item->isVisible() ==
                   expected);
        for (auto item : scene->getInteractiveItems()) {
            BOOST_TEST(item->flags() & QGraphicsItem::ItemIsSelectable);
            BOOST_TEST(item->isSelected() == expected);
        }
    };

    // no selection
    test_selected_items(scene, false);

    // select everything
    scene->m_mol_model->selectAll();
    test_selected_items(scene, true);

    // clear selection
    scene->m_mol_model->clearSelection();
    test_selected_items(scene, false);

    // invert selection
    scene->m_mol_model->invertSelection();
    test_selected_items(scene, true);
    scene->m_mol_model->invertSelection();
    test_selected_items(scene, false);
}

BOOST_AUTO_TEST_CASE(test_ensureCompleteAttachmentPoints)
{
    auto scene = TestScene::getScene();
    import_mol_text(scene->m_mol_model, "CC* |$;;_AP1$|", Format::SMILES);
    auto mol = scene->m_mol_model->getMol();
    auto* ap_atom = mol->getAtomWithIdx(2);
    const auto* ap_atom_item = scene->m_atom_to_atom_item.at(ap_atom);
    auto* ap_bond = mol->getBondWithIdx(1);
    const auto* ap_bond_item = scene->m_bond_to_bond_item.at(ap_bond);

    // test with attachment point atom
    auto complete_items = scene->ensureCompleteAttachmentPoints({ap_atom_item});
    BOOST_TEST(complete_items.size() == 2);
    BOOST_TEST(complete_items.contains(ap_atom_item));
    BOOST_TEST(complete_items.contains(ap_bond_item));

    // test with attachment point bond
    complete_items = scene->ensureCompleteAttachmentPoints({ap_bond_item});
    BOOST_TEST(complete_items.size() == 2);
    BOOST_TEST(complete_items.contains(ap_atom_item));
    BOOST_TEST(complete_items.contains(ap_bond_item));

    // test with non-attachment point atom
    auto* c_atom = mol->getAtomWithIdx(1);
    const auto* c_atom_item = scene->m_atom_to_atom_item.at(c_atom);
    complete_items = scene->ensureCompleteAttachmentPoints({c_atom_item});
    BOOST_TEST(complete_items.size() == 1);
    BOOST_TEST(complete_items.contains(c_atom_item));

    // test with non-attachment point bond
    auto* cc_bond = mol->getBondWithIdx(0);
    const auto* cc_bond_item = scene->m_bond_to_bond_item.at(cc_bond);
    complete_items = scene->ensureCompleteAttachmentPoints({cc_bond_item});
    BOOST_TEST(complete_items.size() == 1);
    BOOST_TEST(complete_items.contains(cc_bond_item));
}

/**
 * Make sure that undoing the deletion of a selected reaction doesn't crash
 * (SKETCH-2150)
 */
BOOST_AUTO_TEST_CASE(test_undo_reaction_delete)
{
    // create a scene with an undo stack
    auto undo_stack = new QUndoStack();
    auto mol_model = new MolModel(undo_stack);
    auto sketcher_model = new SketcherModel();
    auto test_scene = std::make_shared<TestScene>(mol_model, sketcher_model);
    undo_stack->setParent(mol_model);
    mol_model->setParent(test_scene.get());
    sketcher_model->setParent(test_scene.get());

    // add a reaction to the scene
    import_reaction_text(test_scene->m_mol_model, "CC.CC>>CC", Format::SMILES);
    BOOST_TEST(test_scene->getInteractiveItems().size() == 11);
    // select evertyhing, then delete and undo
    test_scene->m_mol_model->selectAll();
    test_scene->m_mol_model->removeSelected();
    BOOST_TEST(test_scene->getInteractiveItems().size() == 0);
    undo_stack->undo();
    BOOST_TEST(test_scene->getInteractiveItems().size() == 11);
}

/**
 * make sure that using the mouse with the plus-arrow tool doesn't crash
 * (SKETCH-2194)
 */
BOOST_AUTO_TEST_CASE(test_arrow_plus_tool_no_crash)
{
    auto scene = TestScene::getScene();
    auto mol_model = scene->m_mol_model;
    auto sketcher_model = scene->m_sketcher_model;
    /**
     * connect reactionArrowAdded. This connection is made by the
     * sketcherWidget, so we need to do it manually here
     */
    mol_model->connect(mol_model, &MolModel::reactionArrowAdded, sketcher_model,
                       &SketcherModel::onReactionArrowAdded);

    auto test_scene = std::make_shared<TestScene>(mol_model, sketcher_model);
    // equip the arrow tool
    sketcher_model->setValues(
        {{ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::ENUMERATION)},
         {ModelKey::ENUMERATION_TOOL,
          QVariant::fromValue(EnumerationTool::RXN_ARROW)}});

    // simulate a mouse click, the scene should equip the plus tool
    QGraphicsSceneMouseEvent pressEvent(QEvent::GraphicsSceneMousePress);
    QGraphicsSceneMouseEvent releaseEvent(QEvent::GraphicsSceneMouseRelease);
    for (auto event : {&pressEvent, &releaseEvent}) {
        event->setScenePos(QPointF(0, 0));
        event->setButton(Qt::LeftButton);
        event->setButtons(Qt::LeftButton);
    }
    test_scene->mousePressEvent(&pressEvent);

    test_scene->mouseReleaseEvent(&releaseEvent);
    BOOST_TEST(mol_model->getNonMolecularObjects().size() == 1);
    BOOST_TEST(sketcher_model->getEnumerationTool() ==
               EnumerationTool::RXN_PLUS);
}

/**
 * Make sure that clicking on empty space with the remove mapping tool after
 * removing a mapping doesn't use the deleted atom item from the previous click
 */
BOOST_AUTO_TEST_CASE(test_remove_mapping_tool_click_after_removal)
{
    auto scene = TestScene::getScene();
    auto* mol_model = scene->m_mol_model;
    import_reaction_text(mol_model, "[CH3:1][CH3:2]>>[CH3:1][CH3:2]",
                         Format::SMILES);
    scene->m_sketcher_model->setValues(
        {{ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::ENUMERATION)},
         {ModelKey::ENUMERATION_TOOL,
          QVariant::fromValue(EnumerationTool::REMOVE_MAPPING)}});

    auto click = [&scene](const QPointF& pos) {
        QGraphicsSceneMouseEvent press_event(QEvent::GraphicsSceneMousePress);
        QGraphicsSceneMouseEvent release_event(
            QEvent::GraphicsSceneMouseRelease);
        for (auto* event : {&press_event, &release_event}) {
            event->setScenePos(pos);
            event->setButton(Qt::LeftButton);
            event->setButtons(Qt::LeftButton);
        }
        scene->mousePressEvent(&press_event);
        scene->mouseReleaseEvent(&release_event);
    };
    auto get_mapping_numbers = [mol_model]() {
        std::vector<int> mapping_numbers;
        for (const auto* atom : mol_model->getMol()->atoms()) {
            mapping_numbers.push_back(atom->getAtomMapNum());
        }
        return mapping_numbers;
    };

    const RDKit::Atom* reactant_atom = nullptr;
    for (const auto* atom : mol_model->getMol()->atoms()) {
        if (atom->getAtomMapNum() == 1 && !mol_model->isProductAtom(atom)) {
            reactant_atom = atom;
        }
    }
    BOOST_REQUIRE(reactant_atom != nullptr);
    // clicking a reactant atom removes its mapping from all atoms
    click(scene->m_atom_to_atom_item.at(reactant_atom)->scenePos());
    auto exp_mapping_numbers = get_mapping_numbers();
    BOOST_TEST(std::count(exp_mapping_numbers.begin(),
                          exp_mapping_numbers.end(), 1) == 0);
    BOOST_TEST(std::count(exp_mapping_numbers.begin(),
                          exp_mapping_numbers.end(), 2) == 2);

    // clicking on empty space must not change anything
    click(QPointF(10000, 10000));
    BOOST_TEST(get_mapping_numbers() == exp_mapping_numbers,
               boost::test_tools::per_element());
}

/**
 * Make sure that dropping a file with an unsupported extension shows an error
 * instead of throwing out of the Qt event handler.
 */
BOOST_AUTO_TEST_CASE(test_drop_unsupported_file)
{
    QTemporaryDir temp_dir;
    auto file_path = temp_dir.filePath("unsupported.pdf");
    QFile file(file_path);
    BOOST_REQUIRE(file.open(QIODevice::WriteOnly));
    file.write("not a structure");
    file.close();

    QWidget parent;
    auto undo_stack = new QUndoStack();
    auto mol_model = new MolModel(undo_stack);
    auto sketcher_model = new SketcherModel();
    TestScene scene(mol_model, sketcher_model, &parent);
    undo_stack->setParent(mol_model);
    mol_model->setParent(&scene);
    sketcher_model->setParent(&scene);
    QSignalSpy import_spy(&scene, &Scene::importTextRequested);

    QMimeData mime_data;
    mime_data.setUrls({QUrl::fromLocalFile(file_path)});
    QGraphicsSceneDragDropEvent event(QEvent::GraphicsSceneDrop);
    event.setMimeData(&mime_data);
    BOOST_CHECK_NO_THROW(QCoreApplication::sendEvent(&scene, &event));
    BOOST_TEST(import_spy.count() == 0);
    BOOST_TEST(parent.findChildren<MessageBoxDialog*>().size() == 1);
}

} // namespace sketcher
} // namespace schrodinger
