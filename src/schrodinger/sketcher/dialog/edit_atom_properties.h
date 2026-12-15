#pragma once

#include <memory>

#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/dialog/modal_dialog.h"
#include "schrodinger/sketcher/view_model/edit_atom_properties_view_model.h"

class QWidget;

namespace RDKit
{
class Atom;
}

namespace Ui
{
class EditAtomPropertiesDialog;
} // namespace Ui

namespace schrodinger
{
namespace sketcher
{

class MolModel;
template <typename TField> class ViewModelBinder;

/**
 * Dialog used to edit all atom/query properties, including the ability to
 * toggle between setting as a fixed element atom or an atom query. All business
 * logic for this dialog is in EditAtomPropertiesViewModel. This class is only
 * responsible for binding the widgets to the ViewModel.
 */
class SKETCHER_API EditAtomPropertiesDialog : public ModalDialog
{
  public:
    /**
     * @param atom The atom to be modified by the dialog
     * @param mol_model The MolModel containing the atom
     * @param parent The Qt parent widget
     */
    EditAtomPropertiesDialog(const RDKit::Atom* atom, MolModel* const mol_model,
                             QWidget* parent = nullptr);
    ~EditAtomPropertiesDialog();

    /**
     * Switch the dialog to the query page and the allowed list query type
     */
    void switchToAllowedList();

  protected:
    std::unique_ptr<Ui::EditAtomPropertiesDialog> ui;
    std::unique_ptr<EditAtomPropertiesViewModel> m_view_model;
    // this must be declared after m_view_model so that it's destroyed first
    std::unique_ptr<ViewModelBinder<EditAtomPropertiesField>> m_binder;

    // overridden QDialog method
    void accept() override;

    /**
     * Connect all widgets to their corresponding ViewModel fields
     */
    void bindWidgets();

    /**
     * Create the periodic table popups for the atom and query periodic table
     * buttons
     */
    void setUpPeriodicTableButtons();

    /**
     * Replace the dark gray icon used for the clear button for all line edits
     * in the dialog with a light gray version
     */
    void changeAllLineEditClearButtonIcons();

    /**
     * Update the atom (non-query) element in response to a selection in the
     * periodic table widget
     * @param element The selected element
     */
    void onAtomPeriodicTableElementSelected(Element element);

    /**
     * Update the query element or element list in response to a selection in
     * the periodic table widget
     * @param element The selected element
     */
    void onQueryPeriodicTableElementSelected(Element element);
};

} // namespace sketcher
} // namespace schrodinger
