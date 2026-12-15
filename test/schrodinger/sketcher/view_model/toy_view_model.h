#pragma once

#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "schrodinger/sketcher/view_model/abstract_view_model.h"

namespace schrodinger
{
namespace sketcher
{

/**
 * The fields of ToyViewModel
 */
enum class ToyField {
    TEXT,            // std::string
    NUMBER,          // int, 0 to MAX_NUMBER
    OPTIONAL_NUMBER, // std::optional<int>, -5 to 5
    CHOICE,          // int, TOY_CHOICES
    BUTTON,          // no value, enabled only when NUMBER is positive
    TAB,             // no value
    CHILD_A,         // int, child of TAB
    CHILD_B,         // std::string, child of TAB
    GRANDCHILD,      // int, child of CHILD_A
    NOT_ADDED,       // never added to the ViewModel
};

inline std::ostream& operator<<(std::ostream& os, const ToyField field)
{
    return os << "ToyField<" << static_cast<int>(field) << ">";
}

const int MAX_NUMBER = 10;
const std::string BUTTON_DISABLED_TOOLTIP = "The number must be positive.";
const std::string CHOICE_TOOLTIP = "Pick a number";

// the first and third choices have their own tooltips, but the second doesn't
const std::vector<Choice> TOY_CHOICES = {
    {1, "One", "The first choice"},
    {2, "Two"},
    {3, "Three", "The third choice"},
};

/**
 * An exception thrown by ToyViewModel::updateDerivedState when
 * m_throw_in_derived_state is true
 */
class DerivedStateError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

/**
 * A minimal AbstractViewModel subclass used to test AbstractViewModel and
 * ViewModelBinder in isolation. The protected AbstractViewModel methods are
 * made public so that tests can call them directly.
 */
class ToyViewModel final : public AbstractViewModel<ToyField>
{
  public:
    using AbstractViewModel::addField;
    using AbstractViewModel::mutableField;
    using AbstractViewModel::setChildFieldsEnabled;
    using AbstractViewModel::setFieldValue;
    using AbstractViewModel::update;

    // when true, updateDerivedState throws a DerivedStateError
    bool m_throw_in_derived_state = false;
    // the number of times that updateDerivedState has been called
    int m_derived_state_count = 0;
    // the arguments of every onValueSet call
    std::vector<std::pair<ToyField, FieldValue>> m_value_set_calls;

    ToyViewModel()
    {
        addField(ToyField::TEXT, {.value = std::string()});
        addField(ToyField::NUMBER,
                 {.value = 0, .minimum = 0, .maximum = MAX_NUMBER});
        addField(ToyField::OPTIONAL_NUMBER,
                 {.value = std::optional<int>(), .minimum = -5, .maximum = 5});
        addField(ToyField::CHOICE, {.value = TOY_CHOICES.front().value,
                                    .choices = TOY_CHOICES,
                                    .tooltip = CHOICE_TOOLTIP});
        addField(ToyField::BUTTON, {.value = std::monostate()});
        addField(ToyField::TAB, {.value = std::monostate()});
        addField(ToyField::CHILD_A, {.value = 0}, ToyField::TAB);
        addField(ToyField::CHILD_B, {.value = std::string()}, ToyField::TAB);
        addField(ToyField::GRANDCHILD, {.value = 0}, ToyField::CHILD_A);
        update([]() {});
        m_derived_state_count = 0;
    }

    /**
     * Letters are acceptable, digits are invalid, and the empty string is
     * intermediate
     */
    ValidationState validateText(const ToyField field,
                                 const std::string& text) const override
    {
        if (field != ToyField::TEXT) {
            return ValidationState::ACCEPTABLE;
        }
        for (char cur_char : text) {
            if (cur_char >= '0' && cur_char <= '9') {
                return ValidationState::INVALID;
            }
        }
        return text.empty() ? ValidationState::INTERMEDIATE
                            : ValidationState::ACCEPTABLE;
    }

  protected:
    void onValueSet(const ToyField field, const FieldValue& old_value) override
    {
        m_value_set_calls.emplace_back(field, old_value);
    }

    void updateDerivedState() override
    {
        ++m_derived_state_count;
        if (m_throw_in_derived_state) {
            throw DerivedStateError("updateDerivedState failed");
        }
        auto& button_state = mutableField(ToyField::BUTTON);
        button_state.enabled = getValue<int>(ToyField::NUMBER) > 0;
        button_state.tooltip =
            button_state.enabled ? std::string() : BUTTON_DISABLED_TOOLTIP;
    }
};

} // namespace sketcher
} // namespace schrodinger
