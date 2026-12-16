#define BOOST_TEST_MODULE test_edit_atom_properties

#include <algorithm>
#include <map>

#include <boost/test/unit_test.hpp>

#include <QDialogButtonBox>
#include <QFrame>
#include <QPushButton>
#include <QValidator>

#include "../test_common.h"
#include "schrodinger/sketcher/dialog/edit_atom_properties.h"
#include "schrodinger/sketcher/ui/ui_edit_atom_properties.h"
#include "schrodinger/sketcher/view_model/view_model_binder.h"
#include "schrodinger/sketcher/widget/periodic_table_widget.h"
#include "schrodinger/sketcher/widget/widget_utils.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<unsigned int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::nullopt_t)
BOOST_TEST_DONT_PRINT_LOG_VALUE(schrodinger::sketcher::QueryType)
BOOST_TEST_DONT_PRINT_LOG_VALUE(schrodinger::sketcher::QueryAromaticity)
BOOST_TEST_DONT_PRINT_LOG_VALUE(schrodinger::sketcher::QueryCount)
BOOST_TEST_DONT_PRINT_LOG_VALUE(schrodinger::sketcher::EnhancedStereo)
BOOST_TEST_DONT_PRINT_LOG_VALUE(
    std::optional<schrodinger::sketcher::EnhancedStereo>)

namespace schrodinger
{
namespace sketcher
{

class TestDialog : public EditAtomPropertiesDialog
{
  public:
    using EditAtomPropertiesDialog::EditAtomPropertiesDialog;
    using EditAtomPropertiesDialog::m_binder;
    using EditAtomPropertiesDialog::m_view_model;
    using EditAtomPropertiesDialog::ui;

    std::shared_ptr<AbstractAtomProperties> getDialogSettings() const
    {
        return m_view_model->getProperties();
    }
};

/**
 * Select the item with the given enum value in the combo box
 */
template <typename T>
static void set_combo_enum(QComboBox* const combo, const T value)
{
    set_combo_box_data(combo, static_cast<int>(value));
}

/**
 * @return the enum value of the currently selected item in the combo box
 */
template <typename T> static T get_combo_enum(const QComboBox* const combo)
{
    return static_cast<T>(combo->currentData().toInt());
}

/**
 * Show the periodic table popup for the given button
 * @return the periodic table widget
 */
static PeriodicTableWidget*
show_periodic_table(const ToolButtonWithPopup* const button)
{
    auto* periodic_table =
        qobject_cast<PeriodicTableWidget*>(button->getPopupWidget());
    BOOST_REQUIRE(periodic_table != nullptr);
    periodic_table->show();
    BOOST_REQUIRE(periodic_table->isVisible());
    return periodic_table;
}

/**
 * Make sure that loading a non-query atom into the dialog updates the widgets
 * to the correct property values
 */
BOOST_AUTO_TEST_CASE(test_load_atom)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "[N++]");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    BOOST_TEST(dialog.ui->set_as_atom_rb->isChecked());
    BOOST_TEST(dialog.ui->atom_query_stacked_wdg->currentWidget() ==
               dialog.ui->edit_atom_page);
    BOOST_TEST(dialog.ui->atom_isotope_sb->optionalValue() == std::nullopt);
    BOOST_TEST(dialog.ui->atom_element_le->text() == "N");
    BOOST_TEST(dialog.ui->atom_charge_sb->value() == 2);
    BOOST_TEST(dialog.ui->atom_unpaired_sb->value() == 3);
}

/**
 * Make sure that loading a query atom into the dialog updates the widgets
 * to the correct property values
 */
BOOST_AUTO_TEST_CASE(test_load_query)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "[nR3++]");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    BOOST_TEST(dialog.ui->set_as_query_rb->isChecked());
    BOOST_TEST(dialog.ui->atom_query_stacked_wdg->currentWidget() ==
               dialog.ui->edit_query_page);
    BOOST_TEST(dialog.ui->edit_query_tab_wdg->currentWidget() ==
               dialog.ui->general_tab);
    BOOST_TEST(get_combo_enum<QueryType>(dialog.ui->query_type_combo) ==
               QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(dialog.ui->query_element_le->text() == "N");
    BOOST_TEST(dialog.ui->query_isotope_sb->optionalValue() == std::nullopt);
    BOOST_TEST(dialog.ui->query_charge_sb->optionalValue() == 2);
    BOOST_TEST(dialog.ui->query_unpaired_sb->optionalValue() == std::nullopt);
    BOOST_TEST(dialog.ui->query_unpaired_sb->optionalValue() == std::nullopt);
    BOOST_TEST(get_combo_enum<QueryAromaticity>(dialog.ui->aromaticity_combo) ==
               QueryAromaticity::AROMATIC);
    BOOST_TEST(get_combo_enum<QueryCount>(dialog.ui->ring_count_combo) ==
               QueryCount::EXACTLY);
    BOOST_TEST(dialog.ui->ring_count_sb->value() == 3);
    BOOST_TEST(get_combo_enum<QueryCount>(dialog.ui->ring_bond_count_combo) ==
               QueryCount::ANY);
}

/**
 * Make sure that getDialogSettings returns an atom properties object with the
 * correct values
 */
BOOST_AUTO_TEST_CASE(test_getDialogSettings)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    auto props = dialog.getDialogSettings();
    BOOST_TEST(!props->isQuery());
    auto* atom_props = static_cast<AtomProperties*>(props.get());
    BOOST_TEST(atom_props->element == Element::C);
    BOOST_TEST(atom_props->isotope == std::nullopt);
    BOOST_TEST(atom_props->charge == 0);

    dialog.ui->atom_element_le->setText("Mg");
    dialog.ui->atom_charge_sb->setValue(2);
    props = dialog.getDialogSettings();
    BOOST_TEST(!props->isQuery());
    atom_props = static_cast<AtomProperties*>(props.get());
    BOOST_TEST(atom_props->element == Element::MG);
    BOOST_TEST(atom_props->isotope == std::nullopt);
    BOOST_TEST(atom_props->charge == 2);

    dialog.ui->set_as_query_rb->click();
    set_combo_enum(dialog.ui->query_type_combo, QueryType::SPECIFIC_ELEMENT);
    dialog.ui->query_element_le->setText("N");
    dialog.ui->query_charge_sb->setOptionalValue(1);
    dialog.ui->query_unpaired_sb->setOptionalValue(2);
    set_combo_enum(dialog.ui->ring_count_combo, QueryCount::EXACTLY);
    dialog.ui->ring_count_sb->setValue(3);
    props = dialog.getDialogSettings();
    BOOST_TEST(props->isQuery());
    auto* query_props = static_cast<AtomQueryProperties*>(props.get());
    BOOST_TEST(query_props->query_type == QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(query_props->element == Element::N);
    BOOST_TEST(query_props->charge == 1);
    BOOST_TEST(query_props->unpaired_electrons == 2);
    BOOST_TEST(query_props->ring_count_type == QueryCount::EXACTLY);
    BOOST_TEST(query_props->ring_count_exact_val == 3);

    // make sure that getDialogSettings ignores disabled widgets even if they
    // have a value in them - switching to "Allowed List" will disable the
    // "Unpaired electrons" spin box
    set_combo_enum(dialog.ui->query_type_combo, QueryType::ALLOWED_LIST);
    props = dialog.getDialogSettings();
    BOOST_TEST(props->isQuery());
    query_props = static_cast<AtomQueryProperties*>(props.get());
    BOOST_TEST(query_props->query_type == QueryType::ALLOWED_LIST);
    BOOST_TEST(query_props->allowed_list == std::vector<Element>{Element::N});
    BOOST_TEST(query_props->charge == 1);
    BOOST_TEST(query_props->unpaired_electrons == std::nullopt);
    BOOST_TEST(query_props->ring_count_type == QueryCount::EXACTLY);
    BOOST_TEST(query_props->ring_count_exact_val == 3);

    // make sure that getDialog settings ignores hidden widgets, such as the
    // ring (bond) count spin box when the ring (bond) count combo box is set to
    // any or positive
    set_combo_enum(dialog.ui->ring_bond_count_combo, QueryCount::EXACTLY);
    dialog.ui->ring_bond_count_sb->setValue(2);
    set_combo_enum(dialog.ui->ring_bond_count_combo, QueryCount::ANY);
    set_combo_enum(dialog.ui->ring_count_combo, QueryCount::POSITIVE);
    props = dialog.getDialogSettings();
    BOOST_TEST(props->isQuery());
    query_props = static_cast<AtomQueryProperties*>(props.get());
    BOOST_TEST(query_props->query_type == QueryType::ALLOWED_LIST);
    BOOST_TEST(query_props->allowed_list == std::vector<Element>{Element::N});
    BOOST_TEST(query_props->charge == 1);
    BOOST_TEST(query_props->unpaired_electrons == std::nullopt);
    BOOST_TEST(query_props->ring_count_type == QueryCount::POSITIVE);
    BOOST_TEST(query_props->ring_count_exact_val == 0);
    BOOST_TEST(query_props->ring_bond_count_type == QueryCount::ANY);
    BOOST_TEST(query_props->ring_bond_count_exact_val == 0);
}

/**
 * Make sure that getDialogSettings returns an atom properties object with the
 * correct enhanced stereo values
 */
BOOST_AUTO_TEST_CASE(test_getDialogSettings_enhanced_stereo)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "N[C@H](C)C(=O)O |&1:1|");
    auto* atom = mol_model.getMol()->getAtomWithIdx(1);
    auto dialog = TestDialog(atom, &mol_model);
    auto props = dialog.getDialogSettings();
    BOOST_TEST(!props->isQuery());
    auto* atom_props = static_cast<AtomProperties*>(props.get());
    BOOST_TEST(atom_props->element == Element::C);
    BOOST_TEST(atom_props->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_AND, 1));

    set_combo_enum(dialog.ui->atom_stereo_combo,
                   RDKit::StereoGroupType::STEREO_OR);
    dialog.ui->atom_stereo_sb->setValue(3);
    props = dialog.getDialogSettings();
    BOOST_TEST(!props->isQuery());
    atom_props = static_cast<AtomProperties*>(props.get());
    BOOST_TEST(atom_props->element == Element::C);
    BOOST_TEST(atom_props->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_OR, 3));

    set_combo_enum(dialog.ui->atom_stereo_combo,
                   RDKit::StereoGroupType::STEREO_ABSOLUTE);
    props = dialog.getDialogSettings();
    BOOST_TEST(!props->isQuery());
    atom_props = static_cast<AtomProperties*>(props.get());
    BOOST_TEST(atom_props->element == Element::C);
    BOOST_TEST(atom_props->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_ABSOLUTE, 0));
}

/**
 * Make sure that settings are transferred between the atom page and the query
 * page when the page is switched. Also make sure that elements are transferred
 * between the query allowed list and the query specific element when we change
 * query type.
 */
BOOST_AUTO_TEST_CASE(test_transferring_settings)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    dialog.ui->atom_charge_sb->setValue(2);

    dialog.ui->set_as_query_rb->click();
    BOOST_TEST(get_combo_enum<QueryType>(dialog.ui->query_type_combo) ==
               QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(dialog.ui->query_element_le->text() == "C");
    BOOST_TEST(dialog.ui->query_charge_sb->optionalValue() == 2);
    dialog.ui->query_charge_sb->setValue(1);

    dialog.ui->set_as_atom_rb->click();
    BOOST_TEST(dialog.ui->atom_charge_sb->value() == 1);
    BOOST_TEST(dialog.ui->atom_element_le->text() == "C");
    dialog.ui->atom_element_le->setText("N");

    dialog.ui->set_as_query_rb->click();
    set_combo_enum(dialog.ui->query_type_combo, QueryType::ALLOWED_LIST);
    BOOST_TEST(get_combo_enum<QueryType>(dialog.ui->query_type_combo) ==
               QueryType::ALLOWED_LIST);
    BOOST_TEST(dialog.ui->element_list_le->text() == "N");
    dialog.ui->element_list_le->setText("Mg, P, K");

    // only the first element of the list should get transferred to the atom
    // element
    dialog.ui->set_as_atom_rb->click();
    BOOST_TEST(dialog.ui->atom_element_le->text() == "Mg");

    // we shouldn't truncate the query element list since the atom element is
    // the same as the first element of the allowed list
    dialog.ui->set_as_query_rb->click();
    BOOST_TEST(dialog.ui->element_list_le->text() == "Mg, P, K");

    dialog.ui->set_as_atom_rb->click();
    BOOST_TEST(dialog.ui->atom_element_le->text() == "Mg");
    dialog.ui->atom_element_le->setText("O");

    // this time, the element list should be completely replaced by the atom
    // element since it was changed
    dialog.ui->set_as_query_rb->click();
    BOOST_TEST(dialog.ui->element_list_le->text() == "O");

    // check that transferring settings between the query element list and the
    // query specific element works
    set_combo_enum(dialog.ui->query_type_combo, QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(dialog.ui->query_element_le->text() == "O");
    dialog.ui->query_element_le->setText("C");
    set_combo_enum(dialog.ui->query_type_combo, QueryType::ALLOWED_LIST);
    BOOST_TEST(dialog.ui->element_list_le->text() == "C");
    dialog.ui->element_list_le->setText("F, Cl, Br");
    set_combo_enum(dialog.ui->query_type_combo, QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(dialog.ui->query_element_le->text() == "F");
    set_combo_enum(dialog.ui->query_type_combo, QueryType::ALLOWED_LIST);
    BOOST_TEST(dialog.ui->element_list_le->text() == "F, Cl, Br");
    set_combo_enum(dialog.ui->query_type_combo, QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(dialog.ui->query_element_le->text() == "F");
    dialog.ui->query_element_le->setText("Ne");
    set_combo_enum(dialog.ui->query_type_combo, QueryType::ALLOWED_LIST);
    BOOST_TEST(dialog.ui->element_list_le->text() == "Ne");
}

/**
 * Make sure that the enabled, visible, and tooltip states from the ViewModel
 * are applied to the widgets
 */
BOOST_AUTO_TEST_CASE(test_widget_states)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    auto* ok_btn = dialog.ui->buttonBox->button(QDialogButtonBox::Ok);
    auto* reset_btn = dialog.ui->buttonBox->button(QDialogButtonBox::Reset);

    // nothing has changed yet
    BOOST_TEST(!ok_btn->isEnabled());
    BOOST_TEST(!reset_btn->isEnabled());
    BOOST_TEST(ok_btn->toolTip() == "No settings have been changed.");

    dialog.ui->atom_element_le->setText("Qz");
    BOOST_TEST(!ok_btn->isEnabled());
    BOOST_TEST(reset_btn->isEnabled());
    BOOST_TEST(ok_btn->toolTip() == "Qz is not a valid element.");

    dialog.ui->atom_element_le->setText("N");
    BOOST_TEST(ok_btn->isEnabled());
    BOOST_TEST(reset_btn->isEnabled());
    BOOST_TEST(ok_btn->toolTip().isEmpty());

    // the enhanced stereo widgets are disabled since the atom doesn't have
    // enhanced stereo
    BOOST_TEST(!dialog.ui->atom_stereo_combo->isEnabled());
    BOOST_TEST(!dialog.ui->atom_stereo_lbl->isEnabled());
    BOOST_TEST(dialog.ui->atom_stereo_sb->isHidden());

    dialog.ui->set_as_query_rb->click();
    BOOST_TEST(dialog.ui->atom_query_stacked_wdg->currentWidget() ==
               dialog.ui->edit_query_page);
    BOOST_TEST(dialog.ui->query_type_stacked_widget->currentWidget() ==
               dialog.ui->query_element_page);
    BOOST_TEST(dialog.ui->query_isotope_sb->isEnabled());
    BOOST_TEST(!dialog.ui->query_periodic_table_btn->isHidden());
    BOOST_TEST(dialog.ui->total_h_sb->isHidden());

    set_combo_enum(dialog.ui->total_h_combo, QueryCount::EXACTLY);
    BOOST_TEST(!dialog.ui->total_h_sb->isHidden());

    set_combo_enum(dialog.ui->query_type_combo, QueryType::SMARTS);
    BOOST_TEST(dialog.ui->query_type_stacked_widget->currentWidget() ==
               dialog.ui->smarts_query_page);
    BOOST_TEST(!dialog.ui->query_isotope_sb->isEnabled());
    BOOST_TEST(!dialog.ui->query_isotope_lbl->isEnabled());
    BOOST_TEST(dialog.ui->query_periodic_table_btn->isHidden());
    auto advanced_idx =
        dialog.ui->edit_query_tab_wdg->indexOf(dialog.ui->advanced_tab);
    BOOST_TEST(!dialog.ui->edit_query_tab_wdg->isTabEnabled(advanced_idx));
    BOOST_TEST(!ok_btn->isEnabled());
    BOOST_TEST(ok_btn->toolTip() == "Missing SMARTS query.");

    dialog.ui->smarts_query_le->setText("[#6]");
    BOOST_TEST(ok_btn->isEnabled());

    // resetting should restore the original atom
    reset_btn->click();
    BOOST_TEST(dialog.ui->set_as_atom_rb->isChecked());
    BOOST_TEST(dialog.ui->atom_query_stacked_wdg->currentWidget() ==
               dialog.ui->edit_atom_page);
    BOOST_TEST(dialog.ui->atom_element_le->text() == "C");
    BOOST_TEST(dialog.ui->smarts_query_le->text().isEmpty());
    BOOST_TEST(!ok_btn->isEnabled());
}

/**
 * Make sure that the Advanced tab's widgets and the ADVANCED_TAB child fields
 * correspond exactly. Otherwise, the ViewModel wouldn't ignore the Advanced tab
 * values for SMARTS queries, or it would ignore values from other tabs. This
 * checks that:
 *   - every widget on the Advanced tab is bound only to fields that were added
 *     with ADVANCED_TAB as their parent
 *   - every child field of ADVANCED_TAB is bound only to widgets on the
 *     Advanced tab
 */
BOOST_AUTO_TEST_CASE(test_advanced_tab_fields)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    using Field = EditAtomPropertiesField;
    auto& view_model = *dialog.m_view_model;
    auto& binder = *dialog.m_binder;
    auto* advanced_tab = dialog.ui->advanced_tab;
    auto child_fields = view_model.getChildFields(Field::ADVANCED_TAB);
    BOOST_TEST(!child_fields.empty());
    auto is_child_field = [&child_fields](const Field field) {
        return std::find(child_fields.begin(), child_fields.end(), field) !=
               child_fields.end();
    };

    // {widget: field} for every bound widget in the dialog
    std::multimap<const QWidget*, Field> widget_to_field;
    for (auto field : view_model.getFields()) {
        for (auto* widget : binder.getBoundWidgets(field)) {
            widget_to_field.emplace(widget, field);
        }
    }

    for (auto field : child_fields) {
        BOOST_TEST_CONTEXT("field " << static_cast<int>(field))
        {
            auto widgets = binder.getBoundWidgets(field);
            BOOST_TEST(!widgets.empty());
            for (auto* widget : widgets) {
                BOOST_TEST_CONTEXT(widget->objectName().toStdString())
                {
                    BOOST_TEST(advanced_tab->isAncestorOf(widget));
                }
            }
        }
    }

    // @return whether any ancestor of the widget below the Advanced tab is
    // bound, in which case the widget is an internal part of the bound widget
    // (e.g. the line edit of a spin box)
    auto has_bound_ancestor = [&](const QWidget* widget) {
        for (auto* ancestor = widget->parentWidget();
             ancestor != nullptr && ancestor != advanced_tab;
             ancestor = ancestor->parentWidget()) {
            if (widget_to_field.count(ancestor)) {
                return true;
            }
        }
        return false;
    };
    // @return whether the widget is a plain container or decoration, which
    // doesn't need to be bound
    auto is_container = [](const QWidget* widget) {
        auto* meta_object = widget->metaObject();
        return meta_object == &QWidget::staticMetaObject ||
               meta_object == &QFrame::staticMetaObject;
    };
    for (auto* widget : advanced_tab->findChildren<QWidget*>()) {
        if (has_bound_ancestor(widget) || is_container(widget)) {
            continue;
        }
        BOOST_TEST_CONTEXT(widget->objectName().toStdString())
        {
            auto [begin, end] = widget_to_field.equal_range(widget);
            BOOST_TEST((begin != end));
            for (auto it = begin; it != end; ++it) {
                BOOST_TEST_INFO("bound to field "
                                << static_cast<int>(it->second));
                BOOST_TEST(is_child_field(it->second));
            }
        }
    }
}

/**
 * Make sure that the element line edits use the ViewModel's validation
 */
BOOST_AUTO_TEST_CASE(test_element_validators)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    auto validate = [](QLineEdit* line_edit, QString text) {
        int pos = 0;
        return line_edit->validator()->validate(text, pos);
    };
    BOOST_TEST(validate(dialog.ui->atom_element_le, "Br") ==
               QValidator::Acceptable);
    BOOST_TEST(validate(dialog.ui->atom_element_le, "Qz") ==
               QValidator::Intermediate);
    BOOST_TEST(validate(dialog.ui->atom_element_le, "C, N") ==
               QValidator::Invalid);
    BOOST_TEST(validate(dialog.ui->element_list_le, "C, N") ==
               QValidator::Acceptable);
    BOOST_TEST(validate(dialog.ui->element_list_le, "C1") ==
               QValidator::Invalid);
    BOOST_TEST(validate(dialog.ui->smarts_query_le, "[C;R1]") ==
               QValidator::Acceptable);
}

/**
 * Make sure that switchToAllowedList switches to the query page with the
 * allowed list query type, transferring the atom element to the list
 */
BOOST_AUTO_TEST_CASE(test_switchToAllowedList)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "N");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    dialog.switchToAllowedList();
    BOOST_TEST(dialog.ui->set_as_query_rb->isChecked());
    BOOST_TEST(get_combo_enum<QueryType>(dialog.ui->query_type_combo) ==
               QueryType::ALLOWED_LIST);
    BOOST_TEST(dialog.ui->query_type_stacked_widget->currentWidget() ==
               dialog.ui->element_list_page);
    BOOST_TEST(dialog.ui->element_list_le->text() == "N");
}

/**
 * Make sure that selecting an element in the atom periodic table sets the atom
 * element and closes the periodic table
 */
BOOST_AUTO_TEST_CASE(test_atom_periodic_table)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    auto* periodic_table =
        show_periodic_table(dialog.ui->atom_periodic_table_btn);
    emit periodic_table->elementSelected(Element::FE);
    BOOST_TEST(dialog.ui->atom_element_le->text() == "Fe");
    BOOST_TEST(!periodic_table->isVisible());
    BOOST_TEST(dialog.getDialogSettings()->element == Element::FE);
}

/**
 * Make sure that selecting an element in the query periodic table replaces a
 * specific element and closes the periodic table, but appends to an allowed
 * list and leaves the periodic table open
 */
BOOST_AUTO_TEST_CASE(test_query_periodic_table)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    dialog.ui->set_as_query_rb->click();
    BOOST_TEST(get_combo_enum<QueryType>(dialog.ui->query_type_combo) ==
               QueryType::SPECIFIC_ELEMENT);

    // specific element
    auto* periodic_table =
        show_periodic_table(dialog.ui->query_periodic_table_btn);
    emit periodic_table->elementSelected(Element::N);
    BOOST_TEST(dialog.ui->query_element_le->text() == "N");
    BOOST_TEST(!periodic_table->isVisible());

    // allowed list
    set_combo_enum(dialog.ui->query_type_combo, QueryType::ALLOWED_LIST);
    BOOST_TEST(dialog.ui->element_list_le->text() == "N");
    show_periodic_table(dialog.ui->query_periodic_table_btn);
    emit periodic_table->elementSelected(Element::O);
    BOOST_TEST(dialog.ui->element_list_le->text() == "N, O");
    BOOST_TEST(periodic_table->isVisible());
    emit periodic_table->elementSelected(Element::S);
    BOOST_TEST(dialog.ui->element_list_le->text() == "N, O, S");
    BOOST_TEST(periodic_table->isVisible());
    auto props = dialog.getDialogSettings();
    BOOST_REQUIRE(props->isQuery());
    auto* query_props = static_cast<AtomQueryProperties*>(props.get());
    BOOST_TEST(query_props->allowed_list ==
               std::vector<Element>({Element::N, Element::O, Element::S}));
    periodic_table->close();
}

/**
 * Make sure that the ViewModel's tooltips are applied to the widgets, their
 * labels, and the individual radio buttons
 */
BOOST_AUTO_TEST_CASE(test_tooltips)
{
    auto undo_stack = QUndoStack();
    auto mol_model = MolModel(&undo_stack);
    import_mol_text(&mol_model, "C");
    auto* atom = mol_model.getMol()->getAtomWithIdx(0);
    auto dialog = TestDialog(atom, &mol_model);
    BOOST_TEST(dialog.ui->atom_isotope_lbl->toolTip() == "Isotope number");
    BOOST_TEST(dialog.ui->atom_isotope_sb->toolTip() == "Isotope number");
    BOOST_TEST(dialog.ui->query_charge_lbl->toolTip() == "Formal charge");
    BOOST_TEST(dialog.ui->query_charge_sb->toolTip() == "Formal charge");
    BOOST_TEST(dialog.ui->element_lbl->toolTip() == "Chemical symbol");
    BOOST_TEST(dialog.ui->atom_periodic_table_btn->toolTip() ==
               "Periodic table");
    BOOST_TEST(dialog.ui->query_periodic_table_btn->toolTip() ==
               "Periodic table");
    BOOST_TEST(dialog.ui->set_as_atom_rb->toolTip() ==
               "Set General properties only");
    BOOST_TEST(dialog.ui->set_as_query_rb->toolTip() ==
               "Set General and/or Advanced properties (used for searching)");
    BOOST_TEST(dialog.ui->ring_count_lbl->toolTip() ==
               dialog.ui->ring_count_sb->toolTip());
    BOOST_TEST(!dialog.ui->ring_count_combo->toolTip().isEmpty());
    BOOST_TEST(dialog.ui->smarts_query_le->toolTip().isEmpty());
}

} // namespace sketcher
} // namespace schrodinger
