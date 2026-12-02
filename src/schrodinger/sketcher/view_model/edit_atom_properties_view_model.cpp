#include "schrodinger/sketcher/view_model/edit_atom_properties_view_model.h"

#include <algorithm>
#include <cctype>
#include <type_traits>
#include <vector>

#include <boost/algorithm/string/trim.hpp>

#include <rdkit/GraphMol/Atom.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>

#include "schrodinger/sketcher/model/mol_model.h"
#include "schrodinger/sketcher/molviewer/constants.h"
#include "schrodinger/sketcher/rdkit/periodic_table.h"

namespace schrodinger
{
namespace sketcher
{

using Field = EditAtomPropertiesField;

// the default value for the R-group field, which matches the default for
// AtomQueryProperties::r_group
const int DEFAULT_RGROUP = 1;
// the maximum R-group number. This matches the QSpinBox default maximum, which
// was used before the range was defined here.
const int MAX_RGROUP = 99;

const std::string NO_CHANGES_TOOLTIP = "No settings have been changed.";

const std::string SET_AS_ATOM_TOOLTIP = "Set General properties only";
const std::string SET_AS_QUERY_TOOLTIP =
    "Set General and/or Advanced properties (used for searching)";
const std::string ELEMENT_TOOLTIP = "Chemical symbol";
const std::string PERIODIC_TABLE_TOOLTIP = "Periodic table";
const std::string ISOTOPE_TOOLTIP = "Isotope number";
const std::string CHARGE_TOOLTIP = "Formal charge";
const std::string UNPAIRED_TOOLTIP =
    "Number of unpaired electrons - defines the radical character of the "
    "system";
const std::string STEREO_TOOLTIP =
    "Chiral center label for enhanced stereochemistry - ABS (absolute) is the "
    "default; AND / OR require a group identifier";
const std::string QUERY_TYPE_TOOLTIP =
    "Category of query - determines behavior and available options";
const std::string RGROUP_TOOLTIP = "R-Group index";
const std::string AROMATICITY_TOOLTIP =
    "Whether this atom must (a) or must not (A) be part of an aromatic ring";
const std::string RING_COUNT_TOOLTIP =
    "Number of SSSR rings that have this atom as a member";
const std::string RING_BOND_COUNT_TOOLTIP = "Number of ring bonds to this atom";

// pairs of (enhanced stereo type field, enhanced stereo group ID field)
const std::vector<std::pair<Field, Field>> ENHANCED_STEREO_FIELDS = {
    {Field::ATOM_STEREO_TYPE, Field::ATOM_STEREO_GROUP_ID},
    {Field::QUERY_STEREO_TYPE, Field::QUERY_STEREO_GROUP_ID},
};

// pairs of (count type field, exact count field)
const std::vector<std::pair<Field, Field>> COUNT_FIELDS = {
    {Field::TOTAL_H_TYPE, Field::TOTAL_H_EXACT_VALUE},
    {Field::RING_COUNT_TYPE, Field::RING_COUNT_EXACT_VALUE},
    {Field::RING_BOND_COUNT_TYPE, Field::RING_BOND_COUNT_EXACT_VALUE},
};

/**
 * @return a choice for the given enum value
 */
template <typename T>
static Choice choice(const T value, std::string label, std::string tooltip = {})
{
    return {static_cast<int>(value), std::move(label), std::move(tooltip)};
}

const std::vector<Choice> SET_AS_CHOICES = {
    choice(AtomOrQuery::ATOM, "Atom", SET_AS_ATOM_TOOLTIP),
    choice(AtomOrQuery::QUERY, "Query", SET_AS_QUERY_TOOLTIP),
};

const std::vector<Choice> STEREO_CHOICES = {
    choice(RDKit::StereoGroupType::STEREO_ABSOLUTE, "ABS"),
    choice(RDKit::StereoGroupType::STEREO_AND, "AND"),
    choice(RDKit::StereoGroupType::STEREO_OR, "OR"),
};

const std::vector<Choice> QUERY_TYPE_CHOICES = {
    choice(QueryType::ALLOWED_LIST, "Allowed List"),
    choice(QueryType::NOT_ALLOWED_LIST, "Not Allowed List"),
    choice(QueryType::WILDCARD, "Wildcard"),
    choice(QueryType::SPECIFIC_ELEMENT, "Specific Element"),
    choice(QueryType::RGROUP, "R-Group"),
    choice(QueryType::SMARTS, "SMARTS"),
};

const std::vector<Choice> WILDCARD_CHOICES = {
    choice(AtomQuery::A, "Any heavy atom (A)"),
    choice(AtomQuery::Q, "Heteroatom (Q)"),
    choice(AtomQuery::M, "Metal (M)"),
    choice(AtomQuery::X, "Halogen (X)"),
    choice(AtomQuery::AH, "Any or H (AH)"),
    choice(AtomQuery::QH, "Hetero or H (QH)"),
    choice(AtomQuery::MH, "Metal or H (MH)"),
    choice(AtomQuery::XH, "Halogen or H (XH)"),
};

const std::vector<Choice> AROMATICITY_CHOICES = {
    choice(QueryAromaticity::ANY, "(any)"),
    choice(QueryAromaticity::AROMATIC, "Aromatic (a)"),
    choice(QueryAromaticity::ALIPHATIC, "Aliphatic (A)"),
};

const std::vector<Choice> ANY_POSITIVE_EXACTLY_CHOICES = {
    choice(QueryCount::ANY, "(any)"),
    choice(QueryCount::POSITIVE, ">0"),
    choice(QueryCount::EXACTLY, "exactly"),
};

const std::vector<Choice> ANY_EXACTLY_CHOICES = {
    choice(QueryCount::ANY, "(any)"),
    choice(QueryCount::EXACTLY, "exactly"),
};

static FieldState text_field(const std::string& tooltip = {})
{
    return {.value = std::string(), .tooltip = tooltip};
}

static FieldState int_field(const int minimum, const int maximum,
                            const std::string& tooltip = {})
{
    return {.value = minimum,
            .minimum = minimum,
            .maximum = maximum,
            .tooltip = tooltip};
}

static FieldState optional_int_field(const int minimum, const int maximum,
                                     const std::string& tooltip = {})
{
    return {.value = std::optional<int>(),
            .minimum = minimum,
            .maximum = maximum,
            .tooltip = tooltip};
}

static FieldState choice_field(const std::vector<Choice>& choices,
                               const std::string& tooltip = {})
{
    return {
        .value = choices.front().value, .choices = choices, .tooltip = tooltip};
}

static FieldState no_value_field(const std::string& tooltip = {})
{
    return {.value = std::monostate(), .tooltip = tooltip};
}

static std::optional<int> to_optional_int(const std::optional<unsigned int> val)
{
    if (!val.has_value()) {
        return std::nullopt;
    }
    return static_cast<int>(*val);
}

static bool is_ascii_letter(const char c)
{
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z');
}

/**
 * Split the given string that contains a list of element names into a list of
 * strings that contain element names (e.g. convert "C, N, O" into ["C", "N",
 * "O"]). Any run of characters other than ASCII letters, digits, and
 * underscores is treated as a separator.
 */
static std::vector<std::string> split_element_list(const std::string& text)
{
    std::vector<std::string> tokens;
    std::string cur_token;
    for (char cur_char : text) {
        if (is_ascii_letter(cur_char) || (cur_char >= '0' && cur_char <= '9') ||
            cur_char == '_') {
            cur_token.push_back(cur_char);
        } else if (!cur_token.empty()) {
            tokens.push_back(cur_token);
            cur_token.clear();
        }
    }
    if (!cur_token.empty()) {
        tokens.push_back(cur_token);
    }
    return tokens;
}

/**
 * Convert the given text to an Element enum value
 * @throw InvalidAtomPropertyError if the text does not specify a valid element
 * (e.g "Qz", "banana", or the empty string)
 */
static Element get_element_from_text(const std::string& text)
{
    if (text.empty()) {
        throw InvalidAtomPropertyError("No element specified.");
    }
    int element_num;
    try {
        // note that symbol_to_atomic_number is case insensitive
        element_num = symbol_to_atomic_number(text);
    } catch (std::runtime_error&) {
        throw InvalidAtomPropertyError(text + " is not a valid element.");
    }
    return Element(element_num);
}

/**
 * @return whether the text specifies a valid element
 */
static bool is_valid_element(const std::string& text)
{
    try {
        get_element_from_text(text);
    } catch (InvalidAtomPropertyError&) {
        return false;
    }
    return true;
}

/**
 * Convert the given text into a vector of Element enum values
 * @throw InvalidAtomPropertyError if the text does not specify any elements
 * (e.g. the string is empty) or if the text specifies any invalid or duplicate
 * element (e.g. "C, N, Qz")
 */
static std::vector<Element> get_elements_from_list(const std::string& text)
{
    auto split_element_text = split_element_list(text);
    std::vector<Element> elements;
    std::transform(split_element_text.begin(), split_element_text.end(),
                   std::back_inserter(elements), get_element_from_text);

    if (elements.empty()) {
        throw InvalidAtomPropertyError("No elements specified.");
    }
    auto elements_copy = elements;
    std::sort(elements_copy.begin(), elements_copy.end());
    auto last = std::unique(elements_copy.begin(), elements_copy.end());
    if (last != elements_copy.end()) {
        throw InvalidAtomPropertyError("Duplicate elements specified.");
    }
    return elements;
}

/**
 * Determine whether the text is acceptable input for an element field. Only
 * letters are allowed (as well as commas and spaces when allow_list is true),
 * and the text is only acceptable if it specifies real elements. (E.g., "C" is
 * acceptable, "Qz" is intermediate, and "C1" is invalid.)
 */
static ValidationState validate_element_text(const std::string& text,
                                             const bool allow_list)
{
    for (char cur_char : text) {
        if (!is_ascii_letter(cur_char) &&
            !(allow_list && (cur_char == ',' || cur_char == ' '))) {
            return ValidationState::INVALID;
        }
    }
    try {
        get_elements_from_list(text);
    } catch (InvalidAtomPropertyError&) {
        return ValidationState::INTERMEDIATE;
    }
    return ValidationState::ACCEPTABLE;
}

/**
 * @return the text with leading and trailing whitespace removed and each
 * internal run of whitespace replaced with a single space
 */
static std::string simplify_whitespace(const std::string& text)
{
    std::string simplified;
    bool pending_space = false;
    for (char cur_char : text) {
        if (std::isspace(static_cast<unsigned char>(cur_char))) {
            pending_space = !simplified.empty();
        } else {
            if (pending_space) {
                simplified.push_back(' ');
                pending_space = false;
            }
            simplified.push_back(cur_char);
        }
    }
    return simplified;
}

/**
 * @return the given SMARTS query with surrounding whitespace removed
 * @throw InvalidAtomPropertyError if the SMARTS query is empty or cannot be
 * parsed
 */
static std::string get_validated_smarts(const std::string& text)
{
    auto smarts = boost::algorithm::trim_copy(text);
    if (smarts.empty()) {
        throw InvalidAtomPropertyError("Missing SMARTS query.");
    }
    std::unique_ptr<RDKit::Atom> atom(RDKit::SmartsToAtom(smarts));
    if (atom == nullptr) {
        throw InvalidAtomPropertyError("Invalid SMARTS query.");
    }
    return smarts;
}

static bool is_list_query_type(const QueryType query_type)
{
    return query_type == QueryType::ALLOWED_LIST ||
           query_type == QueryType::NOT_ALLOWED_LIST;
}

template <typename T> struct is_optional : std::false_type {
};

template <typename T> struct is_optional<std::optional<T>> : std::true_type {
};

EditAtomPropertiesViewModel::EditAtomPropertiesViewModel(
    const RDKit::Atom* const atom, MolModel* const mol_model) :
    m_atom(atom),
    m_mol_model(mol_model),
    m_original_props(read_properties_from_atom(atom))
{
    const auto max_stereo_group_id = static_cast<int>(MAX_STEREO_GROUP_ID);
    addField(Field::SET_AS, choice_field(SET_AS_CHOICES));

    addField(Field::ATOM_ELEMENT, text_field(ELEMENT_TOOLTIP));
    addField(Field::ATOM_PERIODIC_TABLE_BUTTON,
             no_value_field(PERIODIC_TABLE_TOOLTIP));
    addField(Field::ATOM_ISOTOPE,
             optional_int_field(0, MAX_ISOTOPE_VALUE, ISOTOPE_TOOLTIP));
    addField(Field::ATOM_CHARGE,
             int_field(-ATOM_CHARGE_LIMIT, ATOM_CHARGE_LIMIT, CHARGE_TOOLTIP));
    addField(Field::ATOM_UNPAIRED_ELECTRONS,
             int_field(MIN_UNPAIRED_E, MAX_UNPAIRED_E, UNPAIRED_TOOLTIP));
    addField(Field::ATOM_STEREO_TYPE,
             choice_field(STEREO_CHOICES, STEREO_TOOLTIP));
    addField(Field::ATOM_STEREO_GROUP_ID, int_field(1, max_stereo_group_id));

    addField(Field::QUERY_TYPE,
             choice_field(QUERY_TYPE_CHOICES, QUERY_TYPE_TOOLTIP));
    addField(Field::ELEMENT_LIST, text_field());
    addField(Field::WILDCARD, choice_field(WILDCARD_CHOICES));
    addField(Field::QUERY_ELEMENT, text_field());
    addField(Field::RGROUP, int_field(0, MAX_RGROUP, RGROUP_TOOLTIP));
    addField(Field::SMARTS_QUERY, text_field());
    addField(Field::QUERY_PERIODIC_TABLE_BUTTON,
             no_value_field(PERIODIC_TABLE_TOOLTIP));
    addField(Field::QUERY_ISOTOPE,
             optional_int_field(0, MAX_ISOTOPE_VALUE, ISOTOPE_TOOLTIP));
    addField(Field::QUERY_CHARGE,
             optional_int_field(-ATOM_CHARGE_LIMIT, ATOM_CHARGE_LIMIT,
                                CHARGE_TOOLTIP));
    addField(
        Field::QUERY_UNPAIRED_ELECTRONS,
        optional_int_field(MIN_UNPAIRED_E, MAX_UNPAIRED_E, UNPAIRED_TOOLTIP));
    addField(Field::QUERY_STEREO_TYPE,
             choice_field(STEREO_CHOICES, STEREO_TOOLTIP));
    addField(Field::QUERY_STEREO_GROUP_ID, int_field(1, max_stereo_group_id));

    addField(Field::ADVANCED_TAB, no_value_field());
    addField(Field::TOTAL_H_TYPE, choice_field(ANY_POSITIVE_EXACTLY_CHOICES),
             Field::ADVANCED_TAB);
    addField(Field::TOTAL_H_EXACT_VALUE, int_field(0, MAX_QUERY_TOTAL_H),
             Field::ADVANCED_TAB);
    addField(Field::NUM_CONNECTIONS,
             optional_int_field(0, MAX_QUERY_NUM_CONNECTIONS),
             Field::ADVANCED_TAB);
    addField(Field::AROMATICITY,
             choice_field(AROMATICITY_CHOICES, AROMATICITY_TOOLTIP),
             Field::ADVANCED_TAB);
    addField(Field::RING_COUNT_TYPE,
             choice_field(ANY_POSITIVE_EXACTLY_CHOICES, RING_COUNT_TOOLTIP),
             Field::ADVANCED_TAB);
    addField(Field::RING_COUNT_EXACT_VALUE,
             int_field(0, MAX_QUERY_RING_COUNT, RING_COUNT_TOOLTIP),
             Field::ADVANCED_TAB);
    addField(Field::RING_BOND_COUNT_TYPE,
             choice_field(ANY_EXACTLY_CHOICES, RING_BOND_COUNT_TOOLTIP),
             Field::ADVANCED_TAB);
    addField(Field::RING_BOND_COUNT_EXACT_VALUE,
             int_field(0, MAX_QUERY_RING_BOND_COUNT, RING_BOND_COUNT_TOOLTIP),
             Field::ADVANCED_TAB);
    addField(Field::SMALLEST_RING_SIZE,
             optional_int_field(0, MAX_QUERY_SMALLEST_RING_SIZE),
             Field::ADVANCED_TAB);

    // the button tooltips are set in updateButtonsEnabled
    addField(Field::OK_BUTTON, no_value_field());
    addField(Field::RESET_BUTTON, no_value_field());

    reset();
}

void EditAtomPropertiesViewModel::reset()
{
    loadProperties(*m_original_props);
}

void EditAtomPropertiesViewModel::accept()
{
    auto props = getProperties();
    auto [new_atom, maybe_enhanced_stereo] = create_atom_with_properties(props);
    m_mol_model->mutateAtoms({m_atom}, *new_atom, maybe_enhanced_stereo);
}

void EditAtomPropertiesViewModel::loadProperties(
    const AbstractAtomProperties& props)
{
    update([this, &props]() {
        if (props.isQuery()) {
            setFieldValue(Field::SET_AS, static_cast<int>(AtomOrQuery::QUERY));
            // reset the atom fields to defaults
            loadAtomFields(AtomProperties());
            loadQueryFields(static_cast<const AtomQueryProperties&>(props));
        } else {
            setFieldValue(Field::SET_AS, static_cast<int>(AtomOrQuery::ATOM));
            loadAtomFields(static_cast<const AtomProperties&>(props));
            // reset the query fields to defaults
            loadQueryFields(AtomQueryProperties());
        }

        // load the enhanced stereo properties into both the atom and query
        // fields. The enhanced stereo fields are only enabled if the
        // properties contain enhanced stereo, and they show absolute stereo
        // when they're disabled.
        m_enhanced_stereo_enabled = props.enhanced_stereo.has_value();
        EnhancedStereo enhanced_stereo(RDKit::StereoGroupType::STEREO_ABSOLUTE,
                                       1);
        if (m_enhanced_stereo_enabled) {
            enhanced_stereo = *props.enhanced_stereo;
        }
        for (auto [type_field, group_id_field] : ENHANCED_STEREO_FIELDS) {
            setFieldValue(type_field, static_cast<int>(enhanced_stereo.type()));
            setFieldValue(group_id_field,
                          static_cast<int>(enhanced_stereo.groupId()));
        }
    });
}

void EditAtomPropertiesViewModel::loadAtomFields(const AtomProperties& props)
{
    setFieldValue(Field::ATOM_ELEMENT, element_to_symbol(props.element));
    setFieldValue(Field::ATOM_ISOTOPE, to_optional_int(props.isotope));
    setFieldValue(Field::ATOM_CHARGE, props.charge);
    setFieldValue(Field::ATOM_UNPAIRED_ELECTRONS,
                  static_cast<int>(props.unpaired_electrons));
}

void EditAtomPropertiesViewModel::loadQueryFields(
    const AtomQueryProperties& props)
{
    auto query_type = props.query_type;
    setFieldValue(Field::QUERY_TYPE, static_cast<int>(query_type));

    // only the field for the current query type is loaded. The fields for
    // all other query types are reset to their defaults.
    std::string element_list;
    if (is_list_query_type(query_type)) {
        element_list = join_element_symbols(props.allowed_list, ", ");
    }
    setFieldValue(Field::ELEMENT_LIST, element_list);
    auto wildcard =
        query_type == QueryType::WILDCARD ? props.wildcard : AtomQuery::A;
    setFieldValue(Field::WILDCARD, static_cast<int>(wildcard));
    setFieldValue(Field::QUERY_ELEMENT,
                  query_type == QueryType::SPECIFIC_ELEMENT
                      ? element_to_symbol(props.element)
                      : std::string());
    setFieldValue(Field::RGROUP, query_type == QueryType::RGROUP
                                     ? static_cast<int>(props.r_group)
                                     : DEFAULT_RGROUP);
    setFieldValue(Field::SMARTS_QUERY, query_type == QueryType::SMARTS
                                           ? props.smarts_query
                                           : std::string());

    setFieldValue(Field::QUERY_ISOTOPE, to_optional_int(props.isotope));
    setFieldValue(Field::QUERY_CHARGE, props.charge);
    setFieldValue(Field::QUERY_UNPAIRED_ELECTRONS,
                  to_optional_int(props.unpaired_electrons));

    setFieldValue(Field::TOTAL_H_TYPE, static_cast<int>(props.total_h_type));
    setFieldValue(Field::TOTAL_H_EXACT_VALUE,
                  static_cast<int>(props.total_h_exact_val));
    setFieldValue(Field::NUM_CONNECTIONS,
                  to_optional_int(props.num_connections));
    setFieldValue(Field::AROMATICITY, static_cast<int>(props.aromaticity));
    setFieldValue(Field::RING_COUNT_TYPE,
                  static_cast<int>(props.ring_count_type));
    setFieldValue(Field::RING_COUNT_EXACT_VALUE,
                  static_cast<int>(props.ring_count_exact_val));
    setFieldValue(Field::RING_BOND_COUNT_TYPE,
                  static_cast<int>(props.ring_bond_count_type));
    setFieldValue(Field::RING_BOND_COUNT_EXACT_VALUE,
                  static_cast<int>(props.ring_bond_count_exact_val));
    setFieldValue(Field::SMALLEST_RING_SIZE,
                  to_optional_int(props.smallest_ring_size));
}

template <typename T> void
EditAtomPropertiesViewModel::readValueIfActive(const Field field, T& prop) const
{
    if (!isActive(field)) {
        return;
    }
    if constexpr (is_optional<T>::value) {
        auto value = getValue<std::optional<int>>(field);
        if (value.has_value()) {
            prop = static_cast<typename T::value_type>(*value);
        } else {
            prop = std::nullopt;
        }
    } else {
        prop = static_cast<T>(getValue<int>(field));
    }
}

void EditAtomPropertiesViewModel::readEnhancedStereo(
    const Field type_field, const Field group_id_field,
    AbstractAtomProperties& props) const
{
    if (!isActive(type_field)) {
        return;
    }
    EnhancedStereo enhanced_stereo;
    enhanced_stereo.setType(getEnumValue<RDKit::StereoGroupType>(type_field));
    enhanced_stereo.setGroupId(
        isActive(group_id_field) ? getValue<int>(group_id_field) : 0);
    props.enhanced_stereo = enhanced_stereo;
}

std::shared_ptr<AbstractAtomProperties>
EditAtomPropertiesViewModel::getProperties() const
{
    if (getEnumValue<AtomOrQuery>(Field::SET_AS) == AtomOrQuery::ATOM) {
        auto atom_props = std::make_shared<AtomProperties>();
        atom_props->element =
            get_element_from_text(getValue<std::string>(Field::ATOM_ELEMENT));
        readValueIfActive(Field::ATOM_ISOTOPE, atom_props->isotope);
        readValueIfActive(Field::ATOM_CHARGE, atom_props->charge);
        readValueIfActive(Field::ATOM_UNPAIRED_ELECTRONS,
                          atom_props->unpaired_electrons);
        readEnhancedStereo(Field::ATOM_STEREO_TYPE, Field::ATOM_STEREO_GROUP_ID,
                           *atom_props);
        return atom_props;
    }

    auto query_props = std::make_shared<AtomQueryProperties>();
    query_props->query_type = getEnumValue<QueryType>(Field::QUERY_TYPE);
    switch (query_props->query_type) {
        case QueryType::ALLOWED_LIST:
        case QueryType::NOT_ALLOWED_LIST:
            query_props->allowed_list = get_elements_from_list(
                getValue<std::string>(Field::ELEMENT_LIST));
            break;
        case QueryType::WILDCARD:
            query_props->wildcard = getEnumValue<AtomQuery>(Field::WILDCARD);
            break;
        case QueryType::SPECIFIC_ELEMENT:
            query_props->element = get_element_from_text(
                getValue<std::string>(Field::QUERY_ELEMENT));
            break;
        case QueryType::RGROUP:
            query_props->r_group = getValue<int>(Field::RGROUP);
            break;
        case QueryType::SMARTS:
            query_props->smarts_query = get_validated_smarts(
                getValue<std::string>(Field::SMARTS_QUERY));
            break;
    }
    readValueIfActive(Field::QUERY_ISOTOPE, query_props->isotope);
    readValueIfActive(Field::QUERY_CHARGE, query_props->charge);
    readValueIfActive(Field::QUERY_UNPAIRED_ELECTRONS,
                      query_props->unpaired_electrons);
    readEnhancedStereo(Field::QUERY_STEREO_TYPE, Field::QUERY_STEREO_GROUP_ID,
                       *query_props);
    readValueIfActive(Field::TOTAL_H_TYPE, query_props->total_h_type);
    readValueIfActive(Field::TOTAL_H_EXACT_VALUE,
                      query_props->total_h_exact_val);
    readValueIfActive(Field::NUM_CONNECTIONS, query_props->num_connections);
    readValueIfActive(Field::AROMATICITY, query_props->aromaticity);
    readValueIfActive(Field::RING_COUNT_TYPE, query_props->ring_count_type);
    readValueIfActive(Field::RING_COUNT_EXACT_VALUE,
                      query_props->ring_count_exact_val);
    readValueIfActive(Field::RING_BOND_COUNT_TYPE,
                      query_props->ring_bond_count_type);
    readValueIfActive(Field::RING_BOND_COUNT_EXACT_VALUE,
                      query_props->ring_bond_count_exact_val);
    readValueIfActive(Field::SMALLEST_RING_SIZE,
                      query_props->smallest_ring_size);
    return query_props;
}

void EditAtomPropertiesViewModel::switchToAllowedList()
{
    update([this]() {
        setValue(Field::SET_AS, static_cast<int>(AtomOrQuery::QUERY));
        setValue(Field::QUERY_TYPE, static_cast<int>(QueryType::ALLOWED_LIST));
    });
}

void EditAtomPropertiesViewModel::selectAtomElementFromPeriodicTable(
    const Element element)
{
    setValue(Field::ATOM_ELEMENT, element_to_symbol(element));
}

bool EditAtomPropertiesViewModel::selectQueryElementFromPeriodicTable(
    const Element element)
{
    auto symbol = element_to_symbol(element);
    if (getEnumValue<QueryType>(Field::QUERY_TYPE) ==
        QueryType::SPECIFIC_ELEMENT) {
        setValue(Field::QUERY_ELEMENT, symbol);
        return true;
    }
    auto text = simplify_whitespace(getValue<std::string>(Field::ELEMENT_LIST));
    if (!text.empty() && text.back() != ',') {
        text += ", ";
    }
    text += symbol;
    setValue(Field::ELEMENT_LIST, text);
    return false;
}

ValidationState
EditAtomPropertiesViewModel::validateText(const Field field,
                                          const std::string& text) const
{
    switch (field) {
        case Field::ATOM_ELEMENT:
        case Field::QUERY_ELEMENT:
            return validate_element_text(text, /*allow_list = */ false);
        case Field::ELEMENT_LIST:
            return validate_element_text(text, /*allow_list = */ true);
        default:
            return ValidationState::ACCEPTABLE;
    }
}

void EditAtomPropertiesViewModel::onValueSet(const Field field,
                                             const FieldValue& old_value)
{
    if (field == Field::SET_AS) {
        if (getEnumValue<AtomOrQuery>(Field::SET_AS) == AtomOrQuery::ATOM) {
            transferQueryFieldsToAtomFields();
        } else {
            transferAtomFieldsToQueryFields();
        }
    } else if (field == Field::QUERY_TYPE) {
        auto old_type = static_cast<QueryType>(std::get<int>(old_value));
        auto new_type = getEnumValue<QueryType>(Field::QUERY_TYPE);
        transferBetweenQueryTypes(old_type, new_type);
    }
}

void EditAtomPropertiesViewModel::transferQueryFieldsToAtomFields()
{
    auto query_type = getEnumValue<QueryType>(Field::QUERY_TYPE);
    if (query_type == QueryType::SPECIFIC_ELEMENT) {
        setFieldValue(Field::ATOM_ELEMENT,
                      getValue<std::string>(Field::QUERY_ELEMENT));
    } else if (is_list_query_type(query_type)) {
        transferElementListToSpecificElement(Field::ATOM_ELEMENT);
    }
    setFieldValue(Field::ATOM_ISOTOPE,
                  getValue<std::optional<int>>(Field::QUERY_ISOTOPE));
    // the atom fields can't be blank, so use zero instead
    setFieldValue(
        Field::ATOM_CHARGE,
        getValue<std::optional<int>>(Field::QUERY_CHARGE).value_or(0));
    setFieldValue(Field::ATOM_UNPAIRED_ELECTRONS,
                  getValue<std::optional<int>>(Field::QUERY_UNPAIRED_ELECTRONS)
                      .value_or(0));
    if (m_enhanced_stereo_enabled) {
        setFieldValue(Field::ATOM_STEREO_TYPE,
                      getField(Field::QUERY_STEREO_TYPE).value);
        setFieldValue(Field::ATOM_STEREO_GROUP_ID,
                      getField(Field::QUERY_STEREO_GROUP_ID).value);
    }
}

void EditAtomPropertiesViewModel::transferAtomFieldsToQueryFields()
{
    auto query_type = getEnumValue<QueryType>(Field::QUERY_TYPE);
    if (query_type == QueryType::SPECIFIC_ELEMENT) {
        auto atom_element = getValue<std::string>(Field::ATOM_ELEMENT);
        if (is_valid_element(atom_element)) {
            setFieldValue(Field::QUERY_ELEMENT, atom_element);
        }
    } else if (is_list_query_type(query_type)) {
        transferSpecificElementToElementList(Field::ATOM_ELEMENT);
    }
    setFieldValue(Field::QUERY_ISOTOPE,
                  getValue<std::optional<int>>(Field::ATOM_ISOTOPE));

    // There's no way to distinguish between zero and blank in the atom fields,
    // so we don't overwrite a blank query field with zero
    auto transfer_to_optional = [this](const Field from_field,
                                       const Field to_field) {
        auto value = getValue<int>(from_field);
        if (value != 0 || getValue<std::optional<int>>(to_field).has_value()) {
            setFieldValue(to_field, std::optional<int>(value));
        }
    };
    transfer_to_optional(Field::ATOM_CHARGE, Field::QUERY_CHARGE);
    transfer_to_optional(Field::ATOM_UNPAIRED_ELECTRONS,
                         Field::QUERY_UNPAIRED_ELECTRONS);
    if (m_enhanced_stereo_enabled) {
        setFieldValue(Field::QUERY_STEREO_TYPE,
                      getField(Field::ATOM_STEREO_TYPE).value);
        setFieldValue(Field::QUERY_STEREO_GROUP_ID,
                      getField(Field::ATOM_STEREO_GROUP_ID).value);
    }
}

void EditAtomPropertiesViewModel::transferBetweenQueryTypes(
    const QueryType old_type, const QueryType new_type)
{
    if (old_type == QueryType::SPECIFIC_ELEMENT) {
        transferSpecificElementToElementList(Field::QUERY_ELEMENT);
    } else if (is_list_query_type(old_type) && !is_list_query_type(new_type)) {
        transferElementListToSpecificElement(Field::QUERY_ELEMENT);
    }
}

void EditAtomPropertiesViewModel::transferSpecificElementToElementList(
    const Field element_field)
{
    auto element_text = getValue<std::string>(element_field);
    if (!is_valid_element(element_text)) {
        return;
    }
    auto element_list =
        split_element_list(getValue<std::string>(Field::ELEMENT_LIST));
    if (element_list.empty() || element_text != element_list.front()) {
        setFieldValue(Field::ELEMENT_LIST, element_text);
    }
}

void EditAtomPropertiesViewModel::transferElementListToSpecificElement(
    const Field element_field)
{
    auto element_list =
        split_element_list(getValue<std::string>(Field::ELEMENT_LIST));
    if (element_list.empty() || !is_valid_element(element_list.front())) {
        return;
    }
    setFieldValue(element_field, element_list.front());
}

void EditAtomPropertiesViewModel::updateDerivedState()
{
    updateQueryFieldsEnabled();

    for (auto [type_field, group_id_field] : ENHANCED_STEREO_FIELDS) {
        mutableField(type_field).enabled = m_enhanced_stereo_enabled;
        auto& group_id_state = mutableField(group_id_field);
        group_id_state.enabled = m_enhanced_stereo_enabled;
        // the group ID is only used for AND and OR groups
        group_id_state.visible =
            getEnumValue<RDKit::StereoGroupType>(type_field) !=
            RDKit::StereoGroupType::STEREO_ABSOLUTE;
    }

    for (auto [type_field, exact_field] : COUNT_FIELDS) {
        mutableField(exact_field).visible =
            getEnumValue<QueryCount>(type_field) == QueryCount::EXACTLY;
    }

    // this must come last since it depends on which fields are active
    updateButtonsEnabled();
}

void EditAtomPropertiesViewModel::updateQueryFieldsEnabled()
{
    bool show_periodic_table_btn = true;
    bool enable_isotope = true;
    bool enable_charge = true;
    bool enable_unpaired_electrons = true;
    bool enable_advanced = true;
    switch (getEnumValue<QueryType>(Field::QUERY_TYPE)) {
        case QueryType::ALLOWED_LIST:
        case QueryType::NOT_ALLOWED_LIST:
            enable_isotope = false;
            enable_unpaired_electrons = false;
            break;
        case QueryType::WILDCARD:
            show_periodic_table_btn = false;
            enable_unpaired_electrons = false;
            break;
        case QueryType::SPECIFIC_ELEMENT:
            break;
        case QueryType::RGROUP:
            show_periodic_table_btn = false;
            enable_isotope = false;
            enable_charge = false;
            enable_unpaired_electrons = false;
            break;
        case QueryType::SMARTS:
            show_periodic_table_btn = false;
            enable_isotope = false;
            enable_charge = false;
            enable_unpaired_electrons = false;
            enable_advanced = false;
            break;
    }
    mutableField(Field::QUERY_PERIODIC_TABLE_BUTTON).visible =
        show_periodic_table_btn;
    mutableField(Field::QUERY_ISOTOPE).enabled = enable_isotope;
    mutableField(Field::QUERY_CHARGE).enabled = enable_charge;
    mutableField(Field::QUERY_UNPAIRED_ELECTRONS).enabled =
        enable_unpaired_electrons;
    mutableField(Field::ADVANCED_TAB).enabled = enable_advanced;
    setChildFieldsEnabled(Field::ADVANCED_TAB, enable_advanced);
}

void EditAtomPropertiesViewModel::updateButtonsEnabled()
{
    bool enable_ok = true;
    bool enable_reset = true;
    std::string ok_tooltip;
    std::string reset_tooltip;

    // check if the settings are valid
    std::shared_ptr<AbstractAtomProperties> props = nullptr;
    try {
        props = getProperties();
    } catch (InvalidAtomPropertyError& e) {
        enable_ok = false;
        ok_tooltip = e.what();
    }

    // check if the user has changed any settings
    if (props != nullptr && *props == *m_original_props) {
        enable_ok = false;
        enable_reset = false;
        ok_tooltip = reset_tooltip = NO_CHANGES_TOOLTIP;
    }

    auto& ok_state = mutableField(Field::OK_BUTTON);
    ok_state.enabled = enable_ok;
    ok_state.tooltip = ok_tooltip;
    auto& reset_state = mutableField(Field::RESET_BUTTON);
    reset_state.enabled = enable_reset;
    reset_state.tooltip = reset_tooltip;
}

} // namespace sketcher
} // namespace schrodinger
