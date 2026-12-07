#define BOOST_TEST_MODULE test_edit_atom_properties_view_model

#include <map>
#include <ostream>
#include <set>
#include <variant>

#include <boost/test/unit_test.hpp>

#include <QUndoStack>
#include <rdkit/GraphMol/ROMol.h>

#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/sketcher/model/mol_model.h"
#include "schrodinger/sketcher/view_model/edit_atom_properties_view_model.h"

BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<unsigned int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::nullopt_t)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::vector<schrodinger::sketcher::Element>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(schrodinger::sketcher::EnhancedStereo)
BOOST_TEST_DONT_PRINT_LOG_VALUE(
    std::optional<schrodinger::sketcher::EnhancedStereo>)

namespace schrodinger
{
namespace sketcher
{

// allow enum classes to be printed to Boost's test logging
#define PRINT_ENUM(T)                                             \
    std::ostream& operator<<(std::ostream& os, const T value)     \
    {                                                             \
        return os << #T << "<" << static_cast<int>(value) << ">"; \
    }
PRINT_ENUM(AtomOrQuery)
PRINT_ENUM(AtomQuery)
PRINT_ENUM(EditAtomPropertiesField)
PRINT_ENUM(Element)
PRINT_ENUM(QueryAromaticity)
PRINT_ENUM(QueryCount)
PRINT_ENUM(QueryType)
PRINT_ENUM(ValidationState)

using Field = EditAtomPropertiesField;

/**
 * A fixture that provides a MolModel for the ViewModel to edit
 */
struct MolModelFixture {
    QUndoStack undo_stack;
    MolModel mol_model{&undo_stack};

    /**
     * Add a new atom with the given properties to the MolModel
     * @return the new atom
     */
    const RDKit::Atom*
    addAtom(const std::shared_ptr<AbstractAtomProperties>& props)
    {
        mol_model.addAtom(Element::C, RDGeom::Point3D());
        auto* atom = getLastAtom();
        auto [new_atom, maybe_enhanced_stereo] =
            create_atom_with_properties(props);
        mol_model.mutateAtoms({atom}, *new_atom, maybe_enhanced_stereo);
        atom = getLastAtom();
        BOOST_REQUIRE(*read_properties_from_atom(atom) == *props);
        return atom;
    }

    const RDKit::Atom* getLastAtom() const
    {
        auto* mol = mol_model.getMol();
        return mol->getAtomWithIdx(mol->getNumAtoms() - 1);
    }

    /**
     * Create a ViewModel for a new atom with the given properties
     */
    EditAtomPropertiesViewModel
    createViewModel(const std::shared_ptr<AbstractAtomProperties>& props)
    {
        return EditAtomPropertiesViewModel(addAtom(props), &mol_model);
    }

    /**
     * Add the given molecule to the MolModel and create a ViewModel for the
     * specified atom of that molecule
     */
    EditAtomPropertiesViewModel
    createViewModelFromSmiles(const std::string& smiles,
                              const unsigned int atom_idx)
    {
        auto num_atoms = mol_model.getMol()->getNumAtoms();
        mol_model.addMol(*rdkit_extensions::to_rdkit(smiles));
        auto* atom = mol_model.getMol()->getAtomWithIdx(num_atoms + atom_idx);
        return EditAtomPropertiesViewModel(atom, &mol_model);
    }
};

BOOST_FIXTURE_TEST_SUITE(test_edit_atom_properties_view_model_suite,
                         MolModelFixture)

static std::shared_ptr<AtomProperties> carbon()
{
    return std::make_shared<AtomProperties>();
}

/**
 * Set an int field to the given enum value
 */
template <typename T>
static void set_enum(EditAtomPropertiesViewModel& view_model, const Field field,
                     const T value)
{
    view_model.setValue(field, static_cast<int>(value));
}

static std::shared_ptr<AtomProperties>
get_atom_props(const EditAtomPropertiesViewModel& view_model)
{
    auto props = view_model.getProperties();
    BOOST_REQUIRE(!props->isQuery());
    return std::static_pointer_cast<AtomProperties>(props);
}

static std::shared_ptr<AtomQueryProperties>
get_query_props(const EditAtomPropertiesViewModel& view_model)
{
    auto props = view_model.getProperties();
    BOOST_REQUIRE(props->isQuery());
    return std::static_pointer_cast<AtomQueryProperties>(props);
}

/**
 * Make sure that loading atom properties populates both the atom fields and
 * the (default) query fields
 */
BOOST_AUTO_TEST_CASE(test_load_atom)
{
    auto props = std::make_shared<AtomProperties>();
    props->element = Element::N;
    props->charge = 2;
    props->unpaired_electrons = 3;
    auto view_model = createViewModel(props);
    BOOST_TEST(view_model.getEnumValue<AtomOrQuery>(Field::SET_AS) ==
               AtomOrQuery::ATOM);
    BOOST_TEST(view_model.getValue<std::string>(Field::ATOM_ELEMENT) == "N");
    BOOST_TEST(view_model.getValue<std::optional<int>>(Field::ATOM_ISOTOPE) ==
               std::nullopt);
    BOOST_TEST(view_model.getValue<int>(Field::ATOM_CHARGE) == 2);
    BOOST_TEST(view_model.getValue<int>(Field::ATOM_UNPAIRED_ELECTRONS) == 3);
    BOOST_TEST(view_model.getEnumValue<QueryType>(Field::QUERY_TYPE) ==
               QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(view_model.getValue<std::string>(Field::QUERY_ELEMENT) == "C");
    BOOST_TEST(*view_model.getProperties() == *props);
}

/**
 * Make sure that loading query properties populates both the query fields and
 * the (default) atom fields
 */
BOOST_AUTO_TEST_CASE(test_load_query)
{
    auto props = std::make_shared<AtomQueryProperties>();
    props->query_type = QueryType::ALLOWED_LIST;
    props->allowed_list = {Element::N, Element::O};
    props->charge = 1;
    props->aromaticity = QueryAromaticity::AROMATIC;
    props->ring_count_type = QueryCount::EXACTLY;
    props->ring_count_exact_val = 3;
    auto view_model = createViewModel(props);
    BOOST_TEST(view_model.getEnumValue<AtomOrQuery>(Field::SET_AS) ==
               AtomOrQuery::QUERY);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "N, O");
    BOOST_TEST(view_model.getValue<std::string>(Field::QUERY_ELEMENT) == "");
    BOOST_TEST(view_model.getValue<std::optional<int>>(Field::QUERY_CHARGE) ==
               1);
    BOOST_TEST(view_model.getEnumValue<QueryAromaticity>(Field::AROMATICITY) ==
               QueryAromaticity::AROMATIC);
    BOOST_TEST(view_model.getValue<int>(Field::RING_COUNT_EXACT_VALUE) == 3);
    BOOST_TEST(view_model.getField(Field::RING_COUNT_EXACT_VALUE).visible);
    BOOST_TEST(!view_model.getField(Field::TOTAL_H_EXACT_VALUE).visible);
    BOOST_TEST(view_model.getValue<std::string>(Field::ATOM_ELEMENT) == "C");
    BOOST_TEST(*view_model.getProperties() == *props);
}

/**
 * Make sure that the correct query fields are enabled for each query type
 */
BOOST_AUTO_TEST_CASE(test_query_type_enabled_fields)
{
    struct Expected {
        bool periodic_table, isotope, charge, unpaired, advanced;
    };
    std::map<QueryType, Expected> expected = {
        {QueryType::ALLOWED_LIST, {true, false, true, false, true}},
        {QueryType::NOT_ALLOWED_LIST, {true, false, true, false, true}},
        {QueryType::WILDCARD, {false, true, true, false, true}},
        {QueryType::SPECIFIC_ELEMENT, {true, true, true, true, true}},
        {QueryType::RGROUP, {false, false, false, false, true}},
        {QueryType::SMARTS, {false, false, false, false, false}},
    };
    auto view_model = createViewModel(carbon());
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    for (auto [query_type, exp] : expected) {
        BOOST_TEST_CONTEXT(query_type)
        {
            set_enum(view_model, Field::QUERY_TYPE, query_type);
            BOOST_TEST(view_model.getField(Field::QUERY_PERIODIC_TABLE_BUTTON)
                           .visible == exp.periodic_table);
            BOOST_TEST(view_model.isActive(Field::QUERY_ISOTOPE) ==
                       exp.isotope);
            BOOST_TEST(view_model.isActive(Field::QUERY_CHARGE) == exp.charge);
            BOOST_TEST(view_model.isActive(Field::QUERY_UNPAIRED_ELECTRONS) ==
                       exp.unpaired);
            BOOST_TEST(view_model.getField(Field::ADVANCED_TAB).enabled ==
                       exp.advanced);
            BOOST_TEST(view_model.isActive(Field::AROMATICITY) == exp.advanced);
        }
    }
}

/**
 * Make sure that getProperties returns the correct values and ignores inactive
 * fields
 */
BOOST_AUTO_TEST_CASE(test_getProperties)
{
    auto view_model = createViewModel(carbon());
    view_model.setValue(Field::ATOM_ELEMENT, std::string("Mg"));
    view_model.setValue(Field::ATOM_CHARGE, 2);
    auto atom_props = get_atom_props(view_model);
    BOOST_TEST(atom_props->element == Element::MG);
    BOOST_TEST(atom_props->isotope == std::nullopt);
    BOOST_TEST(atom_props->charge == 2);

    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    view_model.setValue(Field::QUERY_ELEMENT, std::string("N"));
    view_model.setValue(Field::QUERY_CHARGE, std::optional<int>(1));
    view_model.setValue(Field::QUERY_UNPAIRED_ELECTRONS, std::optional<int>(2));
    set_enum(view_model, Field::RING_COUNT_TYPE, QueryCount::EXACTLY);
    view_model.setValue(Field::RING_COUNT_EXACT_VALUE, 3);
    auto query_props = get_query_props(view_model);
    BOOST_TEST(query_props->query_type == QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(query_props->element == Element::N);
    BOOST_TEST(query_props->charge == 1);
    BOOST_TEST(query_props->unpaired_electrons == 2);
    BOOST_TEST(query_props->ring_count_type == QueryCount::EXACTLY);
    BOOST_TEST(query_props->ring_count_exact_val == 3);

    // unpaired electrons is disabled for allowed lists
    set_enum(view_model, Field::QUERY_TYPE, QueryType::ALLOWED_LIST);
    query_props = get_query_props(view_model);
    BOOST_TEST(query_props->allowed_list == std::vector<Element>{Element::N});
    BOOST_TEST(query_props->charge == 1);
    BOOST_TEST(query_props->unpaired_electrons == std::nullopt);

    // the exact count is hidden unless the count type is "exactly"
    set_enum(view_model, Field::RING_BOND_COUNT_TYPE, QueryCount::EXACTLY);
    view_model.setValue(Field::RING_BOND_COUNT_EXACT_VALUE, 2);
    set_enum(view_model, Field::RING_BOND_COUNT_TYPE, QueryCount::ANY);
    set_enum(view_model, Field::RING_COUNT_TYPE, QueryCount::POSITIVE);
    query_props = get_query_props(view_model);
    BOOST_TEST(query_props->ring_count_type == QueryCount::POSITIVE);
    BOOST_TEST(query_props->ring_count_exact_val == 0);
    BOOST_TEST(query_props->ring_bond_count_type == QueryCount::ANY);
    BOOST_TEST(query_props->ring_bond_count_exact_val == 0);

    // all advanced properties are ignored for SMARTS queries
    set_enum(view_model, Field::RING_COUNT_TYPE, QueryCount::EXACTLY);
    set_enum(view_model, Field::QUERY_TYPE, QueryType::SMARTS);
    view_model.setValue(Field::SMARTS_QUERY, std::string("  [#6;R]  "));
    query_props = get_query_props(view_model);
    BOOST_TEST(query_props->smarts_query == "[#6;R]");
    BOOST_TEST(query_props->charge == std::nullopt);
    BOOST_TEST(query_props->ring_count_type == QueryCount::ANY);
    BOOST_TEST(query_props->ring_count_exact_val == 0);
}

/**
 * Make sure that getProperties throws for invalid input
 */
BOOST_AUTO_TEST_CASE(test_getProperties_invalid)
{
    auto view_model = createViewModel(carbon());
    auto check_error = [&view_model](const std::string& message) {
        BOOST_CHECK_EXCEPTION(view_model.getProperties(),
                              InvalidAtomPropertyError,
                              [&message](const InvalidAtomPropertyError& e) {
                                  return e.what() == message;
                              });
        auto& ok_state = view_model.getField(Field::OK_BUTTON);
        BOOST_TEST(!ok_state.enabled);
        BOOST_TEST(ok_state.tooltip == message);
    };
    view_model.setValue(Field::ATOM_ELEMENT, std::string(""));
    check_error("No element specified.");
    view_model.setValue(Field::ATOM_ELEMENT, std::string("Qz"));
    check_error("Qz is not a valid element.");

    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    set_enum(view_model, Field::QUERY_TYPE, QueryType::NOT_ALLOWED_LIST);
    view_model.setValue(Field::ELEMENT_LIST, std::string(" , "));
    check_error("No elements specified.");
    view_model.setValue(Field::ELEMENT_LIST, std::string("C, N, C"));
    check_error("Duplicate elements specified.");
    view_model.setValue(Field::ELEMENT_LIST, std::string("C, N, Qz"));
    check_error("Qz is not a valid element.");

    set_enum(view_model, Field::QUERY_TYPE, QueryType::SMARTS);
    check_error("Missing SMARTS query.");
    view_model.setValue(Field::SMARTS_QUERY, std::string("[C;"));
    check_error("Invalid SMARTS query.");
}

/**
 * Make sure that the OK and Reset buttons are only enabled when the settings
 * have been changed, and that reset restores the original settings
 */
BOOST_AUTO_TEST_CASE(test_buttons_and_reset)
{
    auto view_model = createViewModel(carbon());
    auto check_buttons = [&view_model](bool ok_enabled, bool reset_enabled) {
        BOOST_TEST(view_model.getField(Field::OK_BUTTON).enabled == ok_enabled);
        BOOST_TEST(view_model.getField(Field::RESET_BUTTON).enabled ==
                   reset_enabled);
    };
    check_buttons(false, false);
    BOOST_TEST(view_model.getField(Field::OK_BUTTON).tooltip ==
               "No settings have been changed.");

    view_model.setValue(Field::ATOM_CHARGE, 1);
    check_buttons(true, true);
    BOOST_TEST(view_model.getField(Field::OK_BUTTON).tooltip == "");

    // changing a setting back to its original value disables the buttons
    view_model.setValue(Field::ATOM_CHARGE, 0);
    check_buttons(false, false);

    view_model.setValue(Field::ATOM_ELEMENT, std::string("O"));
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    set_enum(view_model, Field::QUERY_TYPE, QueryType::SMARTS);
    view_model.setValue(Field::SMARTS_QUERY, std::string("[#8]"));
    check_buttons(true, true);

    view_model.reset();
    check_buttons(false, false);
    BOOST_TEST(view_model.getEnumValue<AtomOrQuery>(Field::SET_AS) ==
               AtomOrQuery::ATOM);
    BOOST_TEST(view_model.getValue<std::string>(Field::ATOM_ELEMENT) == "C");
    BOOST_TEST(view_model.getEnumValue<QueryType>(Field::QUERY_TYPE) ==
               QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(view_model.getValue<std::string>(Field::SMARTS_QUERY) == "");
}

/**
 * Make sure that the enhanced stereo fields are only enabled if the atom has
 * enhanced stereo, and that the group ID is only used for AND and OR groups
 */
BOOST_AUTO_TEST_CASE(test_enhanced_stereo)
{
    auto no_stereo_view_model = createViewModel(carbon());
    BOOST_TEST(!no_stereo_view_model.isActive(Field::ATOM_STEREO_TYPE));
    BOOST_TEST(!no_stereo_view_model.isActive(Field::QUERY_STEREO_TYPE));
    BOOST_TEST(
        !no_stereo_view_model.getField(Field::ATOM_STEREO_GROUP_ID).visible);
    BOOST_TEST(get_atom_props(no_stereo_view_model)->enhanced_stereo ==
               std::nullopt);

    // enhanced stereo requires a stereocenter, so we can't use a lone carbon
    auto view_model = createViewModelFromSmiles("N[C@H](C)C(=O)O |&1:1|", 1);
    BOOST_TEST(view_model.isActive(Field::ATOM_STEREO_TYPE));
    BOOST_TEST(view_model.isActive(Field::ATOM_STEREO_GROUP_ID));
    BOOST_TEST(view_model.isActive(Field::QUERY_STEREO_TYPE));
    BOOST_TEST(get_atom_props(view_model)->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_AND, 1));

    set_enum(view_model, Field::ATOM_STEREO_TYPE,
             RDKit::StereoGroupType::STEREO_OR);
    view_model.setValue(Field::ATOM_STEREO_GROUP_ID, 3);
    BOOST_TEST(get_atom_props(view_model)->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_OR, 3));

    // the enhanced stereo settings are transferred to the query fields
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_TEST(get_query_props(view_model)->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_OR, 3));
    set_enum(view_model, Field::SET_AS, AtomOrQuery::ATOM);

    set_enum(view_model, Field::ATOM_STEREO_TYPE,
             RDKit::StereoGroupType::STEREO_ABSOLUTE);
    BOOST_TEST(!view_model.getField(Field::ATOM_STEREO_GROUP_ID).visible);
    BOOST_TEST(get_atom_props(view_model)->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_ABSOLUTE, 0));
}

/**
 * Make sure that settings are transferred between the atom fields and the
 * query fields when switching between atom and query, and between the query
 * element and element list when switching query types
 */
BOOST_AUTO_TEST_CASE(test_transferring_settings)
{
    auto view_model = createViewModel(carbon());
    view_model.setValue(Field::ATOM_CHARGE, 2);

    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_TEST(view_model.getValue<std::string>(Field::QUERY_ELEMENT) == "C");
    BOOST_TEST(view_model.getValue<std::optional<int>>(Field::QUERY_CHARGE) ==
               2);
    // a zero atom value shouldn't overwrite a blank query value
    BOOST_TEST(view_model.getValue<std::optional<int>>(
                   Field::QUERY_UNPAIRED_ELECTRONS) == std::nullopt);
    view_model.setValue(Field::QUERY_CHARGE, std::optional<int>(1));

    set_enum(view_model, Field::SET_AS, AtomOrQuery::ATOM);
    BOOST_TEST(view_model.getValue<int>(Field::ATOM_CHARGE) == 1);
    BOOST_TEST(view_model.getValue<std::string>(Field::ATOM_ELEMENT) == "C");
    view_model.setValue(Field::ATOM_ELEMENT, std::string("N"));

    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    set_enum(view_model, Field::QUERY_TYPE, QueryType::ALLOWED_LIST);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "N");
    view_model.setValue(Field::ELEMENT_LIST, std::string("Mg, P, K"));

    // only the first element of the list should get transferred to the atom
    // element
    set_enum(view_model, Field::SET_AS, AtomOrQuery::ATOM);
    BOOST_TEST(view_model.getValue<std::string>(Field::ATOM_ELEMENT) == "Mg");

    // we shouldn't truncate the query element list since the atom element is
    // the same as the first element of the allowed list
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) ==
               "Mg, P, K");

    // this time, the element list should be completely replaced by the atom
    // element since it was changed
    set_enum(view_model, Field::SET_AS, AtomOrQuery::ATOM);
    view_model.setValue(Field::ATOM_ELEMENT, std::string("O"));
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "O");

    // an invalid atom element isn't transferred
    set_enum(view_model, Field::SET_AS, AtomOrQuery::ATOM);
    view_model.setValue(Field::ATOM_ELEMENT, std::string("Qz"));
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "O");

    // transfer between the query element list and the query specific element
    set_enum(view_model, Field::QUERY_TYPE, QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(view_model.getValue<std::string>(Field::QUERY_ELEMENT) == "O");
    view_model.setValue(Field::QUERY_ELEMENT, std::string("C"));
    set_enum(view_model, Field::QUERY_TYPE, QueryType::ALLOWED_LIST);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "C");
    view_model.setValue(Field::ELEMENT_LIST, std::string("F, Cl, Br"));
    set_enum(view_model, Field::QUERY_TYPE, QueryType::NOT_ALLOWED_LIST);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) ==
               "F, Cl, Br");
    set_enum(view_model, Field::QUERY_TYPE, QueryType::SPECIFIC_ELEMENT);
    BOOST_TEST(view_model.getValue<std::string>(Field::QUERY_ELEMENT) == "F");
    set_enum(view_model, Field::QUERY_TYPE, QueryType::ALLOWED_LIST);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) ==
               "F, Cl, Br");
    set_enum(view_model, Field::QUERY_TYPE, QueryType::SPECIFIC_ELEMENT);
    view_model.setValue(Field::QUERY_ELEMENT, std::string("Ne"));
    set_enum(view_model, Field::QUERY_TYPE, QueryType::WILDCARD);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "Ne");
}

/**
 * Make sure that switchToAllowedList transfers the atom element to the list
 */
BOOST_AUTO_TEST_CASE(test_switchToAllowedList)
{
    auto props = carbon();
    props->element = Element::S;
    auto view_model = createViewModel(props);
    view_model.switchToAllowedList();
    BOOST_TEST(view_model.getEnumValue<AtomOrQuery>(Field::SET_AS) ==
               AtomOrQuery::QUERY);
    BOOST_TEST(view_model.getEnumValue<QueryType>(Field::QUERY_TYPE) ==
               QueryType::ALLOWED_LIST);
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "S");
}

/**
 * Make sure that periodic table selections replace a specific element but are
 * appended to an element list
 */
BOOST_AUTO_TEST_CASE(test_periodic_table_selection)
{
    auto view_model = createViewModel(carbon());
    view_model.selectAtomElementFromPeriodicTable(Element::FE);
    BOOST_TEST(view_model.getValue<std::string>(Field::ATOM_ELEMENT) == "Fe");

    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_TEST(view_model.selectQueryElementFromPeriodicTable(Element::N));
    BOOST_TEST(view_model.getValue<std::string>(Field::QUERY_ELEMENT) == "N");

    set_enum(view_model, Field::QUERY_TYPE, QueryType::ALLOWED_LIST);
    view_model.setValue(Field::ELEMENT_LIST, std::string(""));
    BOOST_TEST(!view_model.selectQueryElementFromPeriodicTable(Element::O));
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "O");
    BOOST_TEST(!view_model.selectQueryElementFromPeriodicTable(Element::S));
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) == "O, S");
    view_model.setValue(Field::ELEMENT_LIST, std::string("  O,   S,  "));
    BOOST_TEST(!view_model.selectQueryElementFromPeriodicTable(Element::P));
    BOOST_TEST(view_model.getValue<std::string>(Field::ELEMENT_LIST) ==
               "O, S,P");
}

/**
 * Make sure that element text is validated correctly
 */
BOOST_AUTO_TEST_CASE(test_validateText)
{
    auto view_model = createViewModel(carbon());
    auto validate = [&view_model](Field field, const std::string& text) {
        return view_model.validateText(field, text);
    };
    BOOST_TEST(validate(Field::ATOM_ELEMENT, "C") ==
               ValidationState::ACCEPTABLE);
    BOOST_TEST(validate(Field::ATOM_ELEMENT, "cl") ==
               ValidationState::ACCEPTABLE);
    BOOST_TEST(validate(Field::ATOM_ELEMENT, "") ==
               ValidationState::INTERMEDIATE);
    BOOST_TEST(validate(Field::ATOM_ELEMENT, "Qz") ==
               ValidationState::INTERMEDIATE);
    BOOST_TEST(validate(Field::QUERY_ELEMENT, "C1") ==
               ValidationState::INVALID);
    BOOST_TEST(validate(Field::QUERY_ELEMENT, "C, N") ==
               ValidationState::INVALID);
    BOOST_TEST(validate(Field::ELEMENT_LIST, "C, N") ==
               ValidationState::ACCEPTABLE);
    BOOST_TEST(validate(Field::ELEMENT_LIST, "C, N, ") ==
               ValidationState::ACCEPTABLE);
    BOOST_TEST(validate(Field::ELEMENT_LIST, "C, C") ==
               ValidationState::INTERMEDIATE);
    BOOST_TEST(validate(Field::ELEMENT_LIST, "C; N") ==
               ValidationState::INVALID);
    BOOST_TEST(validate(Field::SMARTS_QUERY, "[C;R1]") ==
               ValidationState::ACCEPTABLE);
}

/**
 * Make sure that fieldChanged is emitted exactly once for each changed field,
 * and only after all fields have been updated
 */
BOOST_AUTO_TEST_CASE(test_fieldChanged)
{
    auto view_model = createViewModel(carbon());
    std::map<Field, int> emit_counts;
    bool isotope_enabled_when_emitted = true;
    view_model.fieldChanged.connect([&](const Field field) {
        ++emit_counts[field];
        isotope_enabled_when_emitted =
            view_model.getField(Field::QUERY_ISOTOPE).enabled;
    });

    // setting a field to its current value shouldn't emit anything
    view_model.setValue(Field::ATOM_CHARGE, 0);
    BOOST_TEST(emit_counts.empty());

    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    emit_counts.clear();
    set_enum(view_model, Field::QUERY_TYPE, QueryType::RGROUP);
    std::map<Field, int> expected = {
        {Field::QUERY_TYPE, 1},
        // the query element is transferred to the element list
        {Field::ELEMENT_LIST, 1},
        {Field::QUERY_PERIODIC_TABLE_BUTTON, 1},
        {Field::QUERY_ISOTOPE, 1},
        {Field::QUERY_CHARGE, 1},
        {Field::QUERY_UNPAIRED_ELECTRONS, 1},
    };
    BOOST_TEST((emit_counts == expected));
    BOOST_TEST(!isotope_enabled_when_emitted);

    // nested updates only emit once
    emit_counts.clear();
    view_model.switchToAllowedList();
    BOOST_TEST(emit_counts[Field::QUERY_TYPE] == 1);
    BOOST_TEST(emit_counts[Field::QUERY_ISOTOPE] == 0);
    BOOST_TEST(emit_counts[Field::QUERY_CHARGE] == 1);
}

/**
 * Make sure that setValue validates and clamps values
 */
BOOST_AUTO_TEST_CASE(test_setValue_coercion)
{
    auto view_model = createViewModel(carbon());
    view_model.setValue(Field::ATOM_CHARGE, 100);
    BOOST_TEST(view_model.getValue<int>(Field::ATOM_CHARGE) == 8);
    view_model.setValue(Field::ATOM_ISOTOPE, std::optional<int>(-5));
    BOOST_TEST(view_model.getValue<std::optional<int>>(Field::ATOM_ISOTOPE) ==
               0);
    view_model.setValue(Field::ATOM_ISOTOPE, std::optional<int>());
    BOOST_TEST(view_model.getValue<std::optional<int>>(Field::ATOM_ISOTOPE) ==
               std::nullopt);
    BOOST_CHECK_THROW(view_model.setValue(Field::ATOM_CHARGE, std::string("1")),
                      std::invalid_argument);
    BOOST_CHECK_THROW(view_model.setValue(Field::QUERY_TYPE, 100),
                      std::invalid_argument);
    BOOST_CHECK_THROW(
        view_model.setValue(Field::OK_BUTTON, std::optional<int>(1)),
        std::invalid_argument);
}

/**
 * Make sure that tooltips are defined by the ViewModel, including shared
 * tooltips and per-choice tooltips
 */
BOOST_AUTO_TEST_CASE(test_tooltips)
{
    auto view_model = createViewModel(carbon());
    BOOST_TEST(view_model.getField(Field::ATOM_ISOTOPE).tooltip ==
               "Isotope number");
    BOOST_TEST(view_model.getField(Field::QUERY_ISOTOPE).tooltip ==
               "Isotope number");
    BOOST_TEST(view_model.getField(Field::ATOM_PERIODIC_TABLE_BUTTON).tooltip ==
               "Periodic table");
    BOOST_TEST(view_model.getField(Field::RING_COUNT_TYPE).tooltip ==
               view_model.getField(Field::RING_COUNT_EXACT_VALUE).tooltip);
    BOOST_TEST(view_model.getField(Field::SMARTS_QUERY).tooltip.empty());

    auto& set_as_choices = view_model.getField(Field::SET_AS).choices;
    BOOST_TEST(set_as_choices.size() == 2);
    BOOST_TEST(set_as_choices[0].tooltip == "Set General properties only");
    BOOST_TEST(set_as_choices[1].tooltip ==
               "Set General and/or Advanced properties (used for searching)");
}

/**
 * Set every int and std::optional<int> field, other than the excluded fields,
 * to a non-default value. The value is chosen generically from the field's
 * state (the last choice for choice fields, or the maximum otherwise) so that
 * fields added in the future are covered automatically.
 */
static void
set_all_values_to_non_default(EditAtomPropertiesViewModel& view_model,
                              const std::set<Field>& excluded_fields)
{
    for (auto field : view_model.getFields()) {
        if (excluded_fields.count(field)) {
            continue;
        }
        auto state = view_model.getField(field);
        if (std::holds_alternative<int>(state.value)) {
            view_model.setValue(field, state.choices.empty()
                                           ? state.maximum
                                           : state.choices.back().value);
        } else if (std::holds_alternative<std::optional<int>>(state.value)) {
            view_model.setValue(field, std::optional<int>(state.maximum));
        } else {
            continue;
        }
        BOOST_TEST_CONTEXT(field)
        {
            BOOST_TEST((view_model.getField(field).value != state.value));
        }
    }
}

/**
 * Make sure that a SMARTS query ignores every field other than the SMARTS
 * query itself, including all fields on the Advanced tab. This doesn't depend
 * on the order of the fields, so any newly added field that isn't disabled for
 * SMARTS queries will cause this test to fail.
 */
BOOST_AUTO_TEST_CASE(test_smarts_ignores_all_other_fields)
{
    auto view_model = createViewModel(carbon());
    set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
    BOOST_REQUIRE(view_model.getEnumValue<QueryType>(Field::QUERY_TYPE) ==
                  QueryType::SPECIFIC_ELEMENT);
    set_all_values_to_non_default(view_model,
                                  {Field::SET_AS, Field::QUERY_TYPE});
    set_enum(view_model, Field::QUERY_TYPE, QueryType::SMARTS);
    view_model.setValue(Field::SMARTS_QUERY, std::string("[#6;R]"));

    // enhanced stereo is only active when the atom has enhanced stereo, so it
    // should be left unset for a plain carbon
    AtomQueryProperties expected;
    expected.query_type = QueryType::SMARTS;
    expected.smarts_query = "[#6;R]";
    BOOST_TEST(*view_model.getProperties() == expected);
}

/**
 * Make sure that the isotope, charge, and unpaired electrons fields are ignored
 * for the query types that disable them, even when they contain non-default
 * values
 */
BOOST_AUTO_TEST_CASE(test_query_types_ignore_disabled_fields)
{
    struct Expected {
        bool isotope, charge, unpaired;
    };
    std::map<QueryType, Expected> expected = {
        {QueryType::ALLOWED_LIST, {false, true, false}},
        {QueryType::NOT_ALLOWED_LIST, {false, true, false}},
        {QueryType::WILDCARD, {true, true, false}},
        {QueryType::SPECIFIC_ELEMENT, {true, true, true}},
        {QueryType::RGROUP, {false, false, false}},
    };
    for (auto [query_type, exp] : expected) {
        BOOST_TEST_CONTEXT(query_type)
        {
            auto view_model = createViewModel(carbon());
            set_enum(view_model, Field::SET_AS, AtomOrQuery::QUERY);
            set_all_values_to_non_default(view_model,
                                          {Field::SET_AS, Field::QUERY_TYPE});
            set_enum(view_model, Field::QUERY_TYPE, query_type);
            auto props = get_query_props(view_model);
            BOOST_TEST(props->query_type == query_type);
            auto check = [&view_model](const auto& prop, const Field field,
                                       const bool used) {
                BOOST_TEST_CONTEXT(field)
                {
                    BOOST_TEST(prop.has_value() == used);
                    if (used && prop.has_value()) {
                        BOOST_TEST(static_cast<int>(*prop) ==
                                   view_model.getField(field).maximum);
                    }
                }
            };
            check(props->isotope, Field::QUERY_ISOTOPE, exp.isotope);
            check(props->charge, Field::QUERY_CHARGE, exp.charge);
            check(props->unpaired_electrons, Field::QUERY_UNPAIRED_ELECTRONS,
                  exp.unpaired);
            // the Advanced tab is only disabled for SMARTS queries
            BOOST_TEST(props->hasAdvancedProperties());
        }
    }
}

/**
 * Make sure that accept applies the current properties to the atom in the
 * MolModel
 */
BOOST_AUTO_TEST_CASE(test_accept)
{
    auto view_model = createViewModel(carbon());
    view_model.setValue(Field::ATOM_ELEMENT, std::string("N"));
    view_model.setValue(Field::ATOM_CHARGE, 1);
    auto expected_props = view_model.getProperties();
    view_model.accept();
    BOOST_TEST(mol_model.getMol()->getNumAtoms() == 1);
    BOOST_TEST(*read_properties_from_atom(getLastAtom()) == *expected_props);

    // make sure that query properties are applied as well
    auto query_view_model = createViewModel(carbon());
    set_enum(query_view_model, Field::SET_AS, AtomOrQuery::QUERY);
    set_enum(query_view_model, Field::QUERY_TYPE, QueryType::ALLOWED_LIST);
    query_view_model.setValue(Field::ELEMENT_LIST, std::string("C, N, O"));
    expected_props = query_view_model.getProperties();
    BOOST_REQUIRE(expected_props->isQuery());
    query_view_model.accept();
    BOOST_TEST(mol_model.getMol()->getNumAtoms() == 2);
    BOOST_TEST(*read_properties_from_atom(getLastAtom()) == *expected_props);

    // make sure that enhanced stereo is applied as well
    auto stereo_view_model =
        createViewModelFromSmiles("N[C@H](C)C(=O)O |&1:1|", 1);
    set_enum(stereo_view_model, Field::ATOM_STEREO_TYPE,
             RDKit::StereoGroupType::STEREO_OR);
    stereo_view_model.setValue(Field::ATOM_STEREO_GROUP_ID, 3);
    expected_props = stereo_view_model.getProperties();
    stereo_view_model.accept();
    // the stereocenter is the second atom of the five-atom molecule
    auto* stereo_atom = mol_model.getMol()->getAtomWithIdx(3);
    BOOST_TEST(*read_properties_from_atom(stereo_atom) == *expected_props);
    BOOST_TEST(read_properties_from_atom(stereo_atom)->enhanced_stereo ==
               EnhancedStereo(RDKit::StereoGroupType::STEREO_OR, 3));

    // invalid properties should throw without modifying the atom
    auto invalid_view_model = createViewModel(carbon());
    invalid_view_model.setValue(Field::ATOM_ELEMENT, std::string("Qz"));
    BOOST_CHECK_THROW(invalid_view_model.accept(), InvalidAtomPropertyError);
    BOOST_TEST(*read_properties_from_atom(getLastAtom()) == *carbon());
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace sketcher
} // namespace schrodinger
