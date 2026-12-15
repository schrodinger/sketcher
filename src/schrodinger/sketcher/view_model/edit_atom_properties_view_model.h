#pragma once

#include <memory>
#include <stdexcept>
#include <string>

#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/rdkit/atom_properties.h"
#include "schrodinger/sketcher/view_model/abstract_view_model.h"

namespace RDKit
{
class Atom;
}

namespace schrodinger
{
namespace sketcher
{

class MolModel;

/**
 * Whether the Edit Atom Properties dialog is editing a fixed-element atom or an
 * atom query
 */
enum class AtomOrQuery {
    ATOM,
    QUERY,
};

/**
 * All fields of the Edit Atom Properties dialog
 */
enum class EditAtomPropertiesField {
    // whether we're editing an atom or a query (int, AtomOrQuery choices)
    SET_AS,

    // fields on the "Set as: Atom" page
    ATOM_ELEMENT,               // std::string
    ATOM_PERIODIC_TABLE_BUTTON, // no value
    ATOM_ISOTOPE,               // std::optional<int>
    ATOM_CHARGE,                // int
    ATOM_UNPAIRED_ELECTRONS,    // int
    ATOM_STEREO_TYPE,           // int, RDKit::StereoGroupType choices
    ATOM_STEREO_GROUP_ID,       // int

    // fields on the "Set as: Query" page
    QUERY_TYPE,                  // int, QueryType choices
    ELEMENT_LIST,                // std::string
    WILDCARD,                    // int, AtomQuery choices
    QUERY_ELEMENT,               // std::string
    RGROUP,                      // int
    SMARTS_QUERY,                // std::string
    QUERY_PERIODIC_TABLE_BUTTON, // no value
    QUERY_ISOTOPE,               // std::optional<int>
    QUERY_CHARGE,                // std::optional<int>
    QUERY_UNPAIRED_ELECTRONS,    // std::optional<int>
    QUERY_STEREO_TYPE,           // int, RDKit::StereoGroupType choices
    QUERY_STEREO_GROUP_ID,       // int

    // fields on the Advanced tab of the query page. All fields on the tab must
    // be added with ADVANCED_TAB as their parent so that they're disabled for
    // SMARTS queries.
    ADVANCED_TAB,                // no value
    TOTAL_H_TYPE,                // int, QueryCount choices
    TOTAL_H_EXACT_VALUE,         // int
    NUM_CONNECTIONS,             // std::optional<int>
    AROMATICITY,                 // int, QueryAromaticity choices
    RING_COUNT_TYPE,             // int, QueryCount choices
    RING_COUNT_EXACT_VALUE,      // int
    RING_BOND_COUNT_TYPE,        // int, QueryCount choices
    RING_BOND_COUNT_EXACT_VALUE, // int
    SMALLEST_RING_SIZE,          // std::optional<int>

    // dialog buttons
    OK_BUTTON,    // no value
    RESET_BUTTON, // no value
};

/**
 * An exception thrown when the user enters an invalid value for a property
 * (e.g. an atomic symbol that doesn't correspond to any element)
 */
class SKETCHER_API InvalidAtomPropertyError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

/**
 * The ViewModel for the Edit Atom Properties dialog. This class contains all
 * of the dialog's business logic, e.g. which fields are enabled for each query
 * type, how values are transferred between the atom and query pages, and how
 * user input is validated.
 */
class SKETCHER_API EditAtomPropertiesViewModel
    : public AbstractViewModel<EditAtomPropertiesField>
{
  public:
    using Field = EditAtomPropertiesField;

    /**
     * @param atom The atom to be modified. The atom's current properties will
     * be loaded on construction and whenever reset is called.
     * @param mol_model The MolModel containing the atom
     */
    EditAtomPropertiesViewModel(const RDKit::Atom* const atom,
                                MolModel* const mol_model);

    /**
     * Reset all fields back to the original properties
     */
    void reset();

    /**
     * Apply the properties currently specified by the fields to the atom. Note
     * that this replaces the atom in the MolModel, so this method should be
     * called at most once.
     * @throw InvalidAtomPropertyError if the user has entered an invalid value,
     * such as an invalid element or SMARTS query
     */
    void accept();

    /**
     * Load the specified atom or atom query properties into all fields
     */
    void loadProperties(const AbstractAtomProperties& props);

    /**
     * @return the atom or atom query properties currently specified by the
     * fields. Fields that are inactive (i.e. disabled or hidden) are ignored.
     * @throw InvalidAtomPropertyError if the user has entered an invalid value,
     * such as an invalid element or SMARTS query
     */
    std::shared_ptr<AbstractAtomProperties> getProperties() const;

    /**
     * Switch to editing a query with the allowed list query type
     */
    void switchToAllowedList();

    /**
     * Update the atom (non-query) element in response to a selection in the
     * periodic table
     */
    void selectAtomElementFromPeriodicTable(const Element element);

    /**
     * Update the query element or the element list in response to a selection
     * in the periodic table. For an allowed or not-allowed list, the element is
     * appended to the list. Otherwise, the element replaces the query element.
     * @return whether the selection is complete and the periodic table should
     * be closed. This will be false when appending to a list, since the user
     * may want to select more elements.
     */
    bool selectQueryElementFromPeriodicTable(const Element element);

    // overridden AbstractViewModel method
    ValidationState validateText(const Field field,
                                 const std::string& text) const override;

  protected:
    const RDKit::Atom* m_atom = nullptr;
    MolModel* m_mol_model = nullptr;
    std::shared_ptr<const AbstractAtomProperties> m_original_props;
    // whether the enhanced stereo fields are enabled, which is determined by
    // whether the most recently loaded properties contained enhanced stereo
    // information
    bool m_enhanced_stereo_enabled = false;

    // overridden AbstractViewModel methods
    void onValueSet(const Field field, const FieldValue& old_value) override;
    void updateDerivedState() override;

    /**
     * Load the specified properties into the "Set as: Atom" fields
     */
    void loadAtomFields(const AtomProperties& props);

    /**
     * Load the specified properties into the "Set as: Query" fields
     */
    void loadQueryFields(const AtomQueryProperties& props);

    /**
     * Copy applicable values from the query fields to the atom fields when the
     * user switches from editing a query to editing an atom
     */
    void transferQueryFieldsToAtomFields();

    /**
     * Copy applicable values from the atom fields to the query fields when the
     * user switches from editing an atom to editing a query
     */
    void transferAtomFieldsToQueryFields();

    /**
     * Transfer elements between the query element and the element list when
     * the user changes the query type
     */
    void transferBetweenQueryTypes(const QueryType old_type,
                                   const QueryType new_type);

    /**
     * Copy the contents of a single element field to the element list field.
     * This method will be a no-op if either of the following are true:
     *   - The single element field does not contain a valid atomic symbol
     *   - The element list already starts with the contents of the single
     *     element field. If this happens, the single element field may have
     *     been populated by truncating the element list. We don't want to
     *     truncate the element list just because the user switched from query
     *     to atom and back, so we refrain from overwriting the element list in
     *     this scenario.
     * @param element_field The single element field to copy from
     */
    void transferSpecificElementToElementList(const Field element_field);

    /**
     * Copy the first element of the element list to a single element field.
     * This method will be a no-op if the element list is empty, or if the
     * first item on the list is not a valid element.
     * @param element_field The single element field to copy to
     */
    void transferElementListToSpecificElement(const Field element_field);

    /**
     * Update the enabled and visible state of the query fields based on the
     * currently selected query type. For SMARTS queries, the Advanced tab and
     * all of its child fields are disabled.
     */
    void updateQueryFieldsEnabled();

    /**
     * Update whether the OK and Reset buttons are enabled. Both buttons will be
     * disabled if the current properties are identical to the original
     * properties. The OK button will also be disabled if the properties are
     * invalid (e.g. an invalid atomic symbol).
     */
    void updateButtonsEnabled();

    /**
     * Add the enhanced stereo settings to props if the enhanced stereo fields
     * are active
     */
    void readEnhancedStereo(const Field type_field, const Field group_id_field,
                            AbstractAtomProperties& props) const;

    /**
     * Copy the value of the specified field into prop if the field is active.
     * Otherwise, prop is left unchanged.
     */
    template <typename T>
    void readValueIfActive(const Field field, T& prop) const;
};

} // namespace sketcher
} // namespace schrodinger
