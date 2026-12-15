#include "schrodinger/sketcher/dialog/edit_atom_properties.h"

#include <QDialogButtonBox>
#include <QPushButton>
#include <QToolButton>

#include "schrodinger/sketcher/molviewer/constants.h"
#include "schrodinger/sketcher/ui/ui_edit_atom_properties.h"
#include "schrodinger/sketcher/view_model/view_model_binder.h"
#include "schrodinger/sketcher/widget/periodic_table_widget.h"

namespace schrodinger
{
namespace sketcher
{

using Field = EditAtomPropertiesField;

/**
 * @return the int value used by the ViewModel for the given enum value
 */
template <typename T> static int to_int(const T enum_value)
{
    return static_cast<int>(enum_value);
}

EditAtomPropertiesDialog::EditAtomPropertiesDialog(const RDKit::Atom* atom,
                                                   MolModel* const mol_model,
                                                   QWidget* parent) :
    ModalDialog(parent)
{
    ui.reset(new Ui::EditAtomPropertiesDialog());
    setupDialogUI(*ui);
    m_view_model =
        std::make_unique<EditAtomPropertiesViewModel>(atom, mol_model);

    setUpPeriodicTableButtons();
    changeAllLineEditClearButtonIcons();
    bindWidgets();

    auto* reset_btn = ui->buttonBox->button(QDialogButtonBox::Reset);
    connect(reset_btn, &QPushButton::clicked, this,
            [this]() { m_view_model->reset(); });
}

EditAtomPropertiesDialog::~EditAtomPropertiesDialog() = default;

void EditAtomPropertiesDialog::bindWidgets()
{
    m_binder = std::make_unique<ViewModelBinder<Field>>(m_view_model.get());
    auto& binder = *m_binder;

    ui->set_as_group->setId(ui->set_as_atom_rb, to_int(AtomOrQuery::ATOM));
    ui->set_as_group->setId(ui->set_as_query_rb, to_int(AtomOrQuery::QUERY));
    binder.bind(Field::SET_AS, ui->set_as_group);
    binder.bindStackedWidget(
        Field::SET_AS, ui->atom_query_stacked_wdg,
        {{to_int(AtomOrQuery::ATOM), ui->edit_atom_page},
         {to_int(AtomOrQuery::QUERY), ui->edit_query_page}});

    // the "Set as: Atom" page
    binder.bind(Field::ATOM_ELEMENT, ui->atom_element_le, ui->element_lbl);
    binder.bindWidgetState(Field::ATOM_PERIODIC_TABLE_BUTTON,
                           ui->atom_periodic_table_btn);
    binder.bind(Field::ATOM_ISOTOPE, ui->atom_isotope_sb, ui->atom_isotope_lbl);
    binder.bind(Field::ATOM_CHARGE, ui->atom_charge_sb, ui->atom_charge_lbl);
    binder.bind(Field::ATOM_UNPAIRED_ELECTRONS, ui->atom_unpaired_sb,
                ui->atom_unpaired_lbl);
    binder.bind(Field::ATOM_STEREO_TYPE, ui->atom_stereo_combo,
                ui->atom_stereo_lbl);
    binder.bind(Field::ATOM_STEREO_GROUP_ID, ui->atom_stereo_sb);

    // the "Set as: Query" page
    binder.bind(Field::QUERY_TYPE, ui->query_type_combo, ui->query_type_lbl);
    binder.bindStackedWidget(
        Field::QUERY_TYPE, ui->query_type_stacked_widget,
        {{to_int(QueryType::ALLOWED_LIST), ui->element_list_page},
         {to_int(QueryType::NOT_ALLOWED_LIST), ui->element_list_page},
         {to_int(QueryType::WILDCARD), ui->wildcard_page},
         {to_int(QueryType::SPECIFIC_ELEMENT), ui->query_element_page},
         {to_int(QueryType::RGROUP), ui->rgroup_page},
         {to_int(QueryType::SMARTS), ui->smarts_query_page}});
    binder.bind(Field::ELEMENT_LIST, ui->element_list_le);
    binder.bind(Field::WILDCARD, ui->wildcard_combo);
    binder.bind(Field::QUERY_ELEMENT, ui->query_element_le);
    binder.bind(Field::RGROUP, ui->rgroup_sb);
    binder.bind(Field::SMARTS_QUERY, ui->smarts_query_le);
    binder.bindWidgetState(Field::QUERY_PERIODIC_TABLE_BUTTON,
                           ui->query_periodic_table_btn);
    binder.bind(Field::QUERY_ISOTOPE, ui->query_isotope_sb,
                ui->query_isotope_lbl);
    binder.bind(Field::QUERY_CHARGE, ui->query_charge_sb, ui->query_charge_lbl);
    binder.bind(Field::QUERY_UNPAIRED_ELECTRONS, ui->query_unpaired_sb,
                ui->query_unpaired_lbl);
    binder.bind(Field::QUERY_STEREO_TYPE, ui->query_stereo_combo,
                ui->query_stereo_lbl);
    binder.bind(Field::QUERY_STEREO_GROUP_ID, ui->query_stereo_sb);

    // the Advanced tab of the query page
    binder.bindTab(Field::ADVANCED_TAB, ui->edit_query_tab_wdg,
                   ui->advanced_tab);
    binder.bind(Field::TOTAL_H_TYPE, ui->total_h_combo, ui->total_h_lbl);
    binder.bind(Field::TOTAL_H_EXACT_VALUE, ui->total_h_sb);
    binder.bind(Field::NUM_CONNECTIONS, ui->num_connections_sb,
                ui->num_connections_lbl);
    binder.bind(Field::AROMATICITY, ui->aromaticity_combo, ui->aromaticity_lbl);
    binder.bind(Field::RING_COUNT_TYPE, ui->ring_count_combo,
                ui->ring_count_lbl);
    binder.bind(Field::RING_COUNT_EXACT_VALUE, ui->ring_count_sb);
    binder.bind(Field::RING_BOND_COUNT_TYPE, ui->ring_bond_count_combo,
                ui->ring_bond_count_lbl);
    binder.bind(Field::RING_BOND_COUNT_EXACT_VALUE, ui->ring_bond_count_sb);
    binder.bind(Field::SMALLEST_RING_SIZE, ui->smallest_ring_size_sb,
                ui->smallest_ring_size_lbl);

    // the dialog buttons
    binder.bindWidgetState(Field::OK_BUTTON,
                           ui->buttonBox->button(QDialogButtonBox::Ok));
    binder.bindWidgetState(Field::RESET_BUTTON,
                           ui->buttonBox->button(QDialogButtonBox::Reset));
}

void EditAtomPropertiesDialog::setUpPeriodicTableButtons()
{
    std::vector<std::pair<ToolButtonWithPopup*,
                          void (EditAtomPropertiesDialog::*)(Element)>>
        periodic_table_mappings = {
            {ui->atom_periodic_table_btn,
             &EditAtomPropertiesDialog::onAtomPeriodicTableElementSelected},
            {ui->query_periodic_table_btn,
             &EditAtomPropertiesDialog::onQueryPeriodicTableElementSelected}};
    for (auto [btn, slot_func] : periodic_table_mappings) {
        auto* periodic_table_widget = new PeriodicTableWidget(this);
        periodic_table_widget->setWindowFlags(Qt::Popup);
        // we'll close the widget manually in the slots since we want it to stay
        // open when we're selecting into a list
        periodic_table_widget->setCloseOnClick(false);
        btn->setPopupDelay(0);
        btn->showPopupIndicator(false);
        btn->setPopupWidget(periodic_table_widget);
        // We still want to leave space for the query periodic table button even
        // when it's hidden. Otherwise, all of the other widgets will be moved
        // slightly whenever the button's visibility is toggled. (The atom
        // periodic table button is never hidden, so this property has no effect
        // on that button.)
        auto size_policy = btn->sizePolicy();
        size_policy.setRetainSizeWhenHidden(true);
        btn->setSizePolicy(size_policy);
        connect(periodic_table_widget, &PeriodicTableWidget::elementSelected,
                this, slot_func);
    }
}

void EditAtomPropertiesDialog::switchToAllowedList()
{
    m_view_model->switchToAllowedList();
}

void EditAtomPropertiesDialog::changeAllLineEditClearButtonIcons()
{
    QIcon new_icon(LINE_EDIT_CLEAR_ICON_PATH);
    for (auto* line_edit : findChildren<QLineEdit*>()) {
        auto* clear_btn = line_edit->findChild<QToolButton*>();
        if (clear_btn != nullptr) {
            clear_btn->setIcon(new_icon);
        }
    }
}

void EditAtomPropertiesDialog::accept()
{
    m_view_model->accept();
    QDialog::accept();
}

void EditAtomPropertiesDialog::onAtomPeriodicTableElementSelected(
    Element element)
{
    m_view_model->selectAtomElementFromPeriodicTable(element);
    ui->atom_periodic_table_btn->getPopupWidget()->close();
}

void EditAtomPropertiesDialog::onQueryPeriodicTableElementSelected(
    Element element)
{
    if (m_view_model->selectQueryElementFromPeriodicTable(element)) {
        ui->query_periodic_table_btn->getPopupWidget()->close();
    }
#ifdef __EMSCRIPTEN__
    // On WASM builds, the dialog will incorrectly be moved in front of the
    // periodic table whenever the dialog's OK button gets re-enabled, so make
    // sure that we put the periodic table back in front
    ui->query_periodic_table_btn->getPopupWidget()->raise();
#endif
}

} // namespace sketcher
} // namespace schrodinger
