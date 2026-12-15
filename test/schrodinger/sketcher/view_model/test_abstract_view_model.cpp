#define BOOST_TEST_MODULE test_abstract_view_model

#include <map>
#include <stdexcept>
#include <vector>

#include <boost/test/unit_test.hpp>

#include "toy_view_model.h"

BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::vector<schrodinger::sketcher::ToyField>)

namespace schrodinger
{
namespace sketcher
{

/**
 * An exception thrown by the functions passed to update in these tests
 */
class UpdateError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

/**
 * A fixture that records every fieldChanged emission
 */
struct ToyViewModelFixture {
    ToyViewModel view_model;
    std::vector<ToyField> emitted;
    boost::signals2::scoped_connection connection =
        view_model.fieldChanged.connect(
            [this](const ToyField field) { emitted.push_back(field); });

    /**
     * Make sure that the ViewModel isn't stuck inside of an update, i.e. that
     * mutableField throws outside of an update and that a later update emits
     * fieldChanged as normal
     */
    void checkUsable()
    {
        BOOST_CHECK_THROW(view_model.mutableField(ToyField::TEXT),
                          std::logic_error);
        emitted.clear();
        auto text = view_model.getValue<std::string>(ToyField::TEXT) + "a";
        view_model.setValue(ToyField::TEXT, text);
        BOOST_TEST(view_model.getValue<std::string>(ToyField::TEXT) == text);
        BOOST_TEST(emitted == std::vector<ToyField>{ToyField::TEXT});
    }
};

BOOST_FIXTURE_TEST_SUITE(test_abstract_view_model_suite, ToyViewModelFixture)

/**
 * Make sure that setValue updates the value, calls onValueSet with the old
 * value, updates derived state, and emits fieldChanged for every changed field
 */
BOOST_AUTO_TEST_CASE(test_setValue)
{
    view_model.setValue(ToyField::NUMBER, 3);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 3);
    BOOST_TEST(view_model.m_value_set_calls.size() == 1);
    BOOST_TEST(
        (view_model.m_value_set_calls.front().first == ToyField::NUMBER));
    BOOST_TEST((view_model.m_value_set_calls.front().second == FieldValue(0)));
    BOOST_TEST(view_model.m_derived_state_count == 1);
    BOOST_TEST(view_model.getField(ToyField::BUTTON).enabled);
    // the button state is derived from the number
    BOOST_TEST(
        (emitted == std::vector<ToyField>{ToyField::NUMBER, ToyField::BUTTON}));

    // setting the current value does nothing
    emitted.clear();
    view_model.setValue(ToyField::NUMBER, 3);
    BOOST_TEST(emitted.empty());
    BOOST_TEST(view_model.m_value_set_calls.size() == 1);
    BOOST_TEST(view_model.m_derived_state_count == 1);
}

/**
 * Make sure that the ViewModel remains usable after the function passed to
 * update throws, and that the changes made before the exception are still
 * emitted
 */
BOOST_AUTO_TEST_CASE(test_exception_in_update)
{
    BOOST_CHECK_THROW(view_model.update([this]() {
        view_model.setFieldValue(ToyField::NUMBER, 5);
        throw UpdateError("update failed");
    }),
                      UpdateError);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 5);
    // derived state was still updated
    BOOST_TEST(view_model.getField(ToyField::BUTTON).enabled);
    BOOST_TEST(
        (emitted == std::vector<ToyField>{ToyField::NUMBER, ToyField::BUTTON}));
    checkUsable();

    // the same should be true for an exception thrown from a nested update
    emitted.clear();
    BOOST_CHECK_THROW(view_model.update([this]() {
        view_model.setFieldValue(ToyField::NUMBER, 0);
        view_model.update([]() { throw UpdateError("nested update failed"); });
    }),
                      UpdateError);
    BOOST_TEST(
        (emitted == std::vector<ToyField>{ToyField::NUMBER, ToyField::BUTTON}));
    checkUsable();

    // a nested update that throws can be recovered from by the outer update
    emitted.clear();
    view_model.update([this]() {
        try {
            view_model.update([this]() {
                view_model.setFieldValue(ToyField::NUMBER, 1);
                throw UpdateError("nested update failed");
            });
        } catch (const UpdateError&) {
        }
        // we're still inside of the outer update
        view_model.setFieldValue(ToyField::NUMBER, 2);
        BOOST_TEST(emitted.empty());
    });
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 2);
    BOOST_TEST(
        (emitted == std::vector<ToyField>{ToyField::NUMBER, ToyField::BUTTON}));
    checkUsable();
}

/**
 * Make sure that the ViewModel remains usable after updateDerivedState throws,
 * and that an exception from the update function takes precedence over an
 * exception from updateDerivedState
 */
BOOST_AUTO_TEST_CASE(test_exception_in_updateDerivedState)
{
    view_model.m_throw_in_derived_state = true;
    BOOST_CHECK_THROW(view_model.setValue(ToyField::NUMBER, 4),
                      DerivedStateError);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 4);
    // the value change is still emitted
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::NUMBER});

    // the exception from the update function should be the one that
    // propagates
    BOOST_CHECK_THROW(
        view_model.update([]() { throw UpdateError("update failed"); }),
        UpdateError);

    // the button state is derived again once updateDerivedState succeeds
    view_model.m_throw_in_derived_state = false;
    emitted.clear();
    view_model.update([]() {});
    BOOST_TEST(view_model.getField(ToyField::BUTTON).enabled);
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::BUTTON});
    checkUsable();
}

/**
 * Make sure that mutableField and setFieldValue can be used inside of update
 * and updateDerivedState but not outside of an update
 */
BOOST_AUTO_TEST_CASE(test_mutableField_outside_update)
{
    BOOST_CHECK_THROW(view_model.mutableField(ToyField::NUMBER),
                      std::logic_error);
    BOOST_CHECK_THROW(view_model.setFieldValue(ToyField::NUMBER, 1),
                      std::logic_error);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 0);
    BOOST_TEST(emitted.empty());
    view_model.update(
        [this]() { view_model.mutableField(ToyField::TEXT).visible = false; });
    BOOST_TEST(!view_model.getField(ToyField::TEXT).visible);
    BOOST_TEST(!view_model.isActive(ToyField::TEXT));
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::TEXT});
}

/**
 * Make sure that nested updates only update derived state and emit signals
 * once, after the outermost update finishes
 */
BOOST_AUTO_TEST_CASE(test_nested_updates)
{
    view_model.update([this]() {
        view_model.update(
            [this]() { view_model.setValue(ToyField::NUMBER, 1); });
        view_model.update(
            [this]() { view_model.setValue(ToyField::NUMBER, 2); });
        view_model.setValue(ToyField::TEXT, std::string("abc"));
        BOOST_TEST(emitted.empty());
        BOOST_TEST(view_model.m_derived_state_count == 0);
    });
    BOOST_TEST(view_model.m_derived_state_count == 1);
    BOOST_TEST(
        (emitted == std::vector<ToyField>{ToyField::TEXT, ToyField::NUMBER,
                                          ToyField::BUTTON}));
    // onValueSet is still called for every individual setValue call
    BOOST_TEST(view_model.m_value_set_calls.size() == 3);

    // a field that is changed and then changed back isn't emitted
    emitted.clear();
    view_model.update([this]() {
        view_model.setValue(ToyField::NUMBER, 7);
        view_model.setValue(ToyField::NUMBER, 2);
    });
    BOOST_TEST(emitted.empty());
}

/**
 * Make sure that a slot connected to fieldChanged can trigger another update,
 * and that the ViewModel is fully up to date when the slot is called
 */
BOOST_AUTO_TEST_CASE(test_slot_triggers_update)
{
    std::map<ToyField, int> emit_counts;
    bool button_enabled_when_emitted = false;
    view_model.fieldChanged.connect([&](const ToyField field) {
        ++emit_counts[field];
        if (field == ToyField::NUMBER) {
            button_enabled_when_emitted =
                view_model.getField(ToyField::BUTTON).enabled;
            // mirror the number into the text field
            view_model.setValue(
                ToyField::TEXT,
                std::to_string(view_model.getValue<int>(ToyField::NUMBER)));
        }
    });
    view_model.setValue(ToyField::NUMBER, 6);
    BOOST_TEST(button_enabled_when_emitted);
    BOOST_TEST(view_model.getValue<std::string>(ToyField::TEXT) == "6");
    std::map<ToyField, int> expected = {
        {ToyField::NUMBER, 1},
        {ToyField::BUTTON, 1},
        {ToyField::TEXT, 1},
    };
    BOOST_TEST((emit_counts == expected));
    // the second update emits TEXT while the first update is still emitting
    // NUMBER, so TEXT is recorded between NUMBER and BUTTON
    BOOST_TEST(
        (emitted == std::vector<ToyField>{ToyField::NUMBER, ToyField::TEXT,
                                          ToyField::BUTTON}));
    checkUsable();
}

/**
 * Make sure that fieldChanged is emitted when an out-of-range value is clamped
 * back to the field's current value, so that views can re-sync, but that an
 * exactly equal value emits nothing
 */
BOOST_AUTO_TEST_CASE(test_clamped_resync)
{
    view_model.setValue(ToyField::NUMBER, MAX_NUMBER);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == MAX_NUMBER);
    emitted.clear();
    view_model.m_value_set_calls.clear();
    view_model.m_derived_state_count = 0;

    view_model.setValue(ToyField::NUMBER, MAX_NUMBER + 5);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == MAX_NUMBER);
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::NUMBER});
    // nothing changed, so there's no need to run an update
    BOOST_TEST(view_model.m_value_set_calls.empty());
    BOOST_TEST(view_model.m_derived_state_count == 0);

    emitted.clear();
    view_model.setValue(ToyField::NUMBER, MAX_NUMBER);
    BOOST_TEST(emitted.empty());

    // the same applies to optional ints
    view_model.setValue(ToyField::OPTIONAL_NUMBER, std::optional<int>(-5));
    emitted.clear();
    view_model.setValue(ToyField::OPTIONAL_NUMBER, std::optional<int>(-50));
    BOOST_TEST(view_model.getValue<std::optional<int>>(
                   ToyField::OPTIONAL_NUMBER) == -5);
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::OPTIONAL_NUMBER});
    emitted.clear();
    view_model.setValue(ToyField::OPTIONAL_NUMBER, std::optional<int>(-5));
    BOOST_TEST(emitted.empty());

    // inside of an update, the re-sync is emitted once the update finishes,
    // and only once even if it's requested repeatedly
    view_model.update([this]() {
        view_model.setValue(ToyField::NUMBER, MAX_NUMBER + 1);
        view_model.setValue(ToyField::NUMBER, MAX_NUMBER + 2);
        BOOST_TEST(emitted.empty());
    });
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::NUMBER});

    // a re-sync request doesn't leak into later updates
    emitted.clear();
    view_model.setValue(ToyField::TEXT, std::string("abc"));
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::TEXT});
}

/**
 * Make sure that setValue rejects values of the wrong type and values that
 * aren't valid choices, without modifying or emitting anything
 */
BOOST_AUTO_TEST_CASE(test_validation_errors)
{
    BOOST_CHECK_THROW(view_model.setValue(ToyField::NUMBER, std::string("1")),
                      std::invalid_argument);
    BOOST_CHECK_THROW(
        view_model.setValue(ToyField::NUMBER, std::optional<int>(1)),
        std::invalid_argument);
    BOOST_CHECK_THROW(view_model.setValue(ToyField::OPTIONAL_NUMBER, 1),
                      std::invalid_argument);
    BOOST_CHECK_THROW(view_model.setValue(ToyField::TEXT, 1),
                      std::invalid_argument);
    BOOST_CHECK_THROW(view_model.setValue(ToyField::BUTTON, 1),
                      std::invalid_argument);
    BOOST_CHECK_THROW(view_model.setValue(ToyField::CHOICE, 4),
                      std::invalid_argument);
    // choice fields aren't clamped
    BOOST_CHECK_THROW(view_model.setValue(ToyField::CHOICE, 0),
                      std::invalid_argument);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 0);
    BOOST_TEST(view_model.getValue<int>(ToyField::CHOICE) == 1);
    BOOST_TEST(emitted.empty());
    BOOST_TEST(view_model.m_value_set_calls.empty());

    // the same validation applies to setFieldValue
    BOOST_CHECK_THROW(view_model.update([this]() {
        view_model.setFieldValue(ToyField::CHOICE, 4);
    }),
                      std::invalid_argument);
    BOOST_TEST(view_model.getValue<int>(ToyField::CHOICE) == 1);

    view_model.setValue(ToyField::CHOICE, 3);
    BOOST_TEST(view_model.getValue<int>(ToyField::CHOICE) == 3);
    checkUsable();
}

/**
 * Make sure that getFields returns every field that was added
 */
BOOST_AUTO_TEST_CASE(test_getFields)
{
    std::vector<ToyField> expected = {
        ToyField::TEXT,    ToyField::NUMBER,  ToyField::OPTIONAL_NUMBER,
        ToyField::CHOICE,  ToyField::BUTTON,  ToyField::TAB,
        ToyField::CHILD_A, ToyField::CHILD_B, ToyField::GRANDCHILD,
    };
    BOOST_TEST(view_model.getFields() == expected);
}

/**
 * Make sure that child fields can be looked up and enabled or disabled using
 * their parent
 */
BOOST_AUTO_TEST_CASE(test_child_fields)
{
    // only direct children are returned
    BOOST_TEST((view_model.getChildFields(ToyField::TAB) ==
                std::vector<ToyField>{ToyField::CHILD_A, ToyField::CHILD_B}));
    BOOST_TEST(view_model.getChildFields(ToyField::CHILD_A) ==
               std::vector<ToyField>{ToyField::GRANDCHILD});
    BOOST_TEST(view_model.getChildFields(ToyField::TEXT).empty());

    // setChildFieldsEnabled may only be used inside of an update
    BOOST_CHECK_THROW(view_model.setChildFieldsEnabled(ToyField::TAB, false),
                      std::logic_error);
    BOOST_TEST(view_model.getField(ToyField::CHILD_A).enabled);

    view_model.update(
        [this]() { view_model.setChildFieldsEnabled(ToyField::TAB, false); });
    BOOST_TEST(!view_model.isActive(ToyField::CHILD_A));
    BOOST_TEST(!view_model.isActive(ToyField::CHILD_B));
    // the parent and grandchildren are unaffected
    BOOST_TEST(view_model.isActive(ToyField::TAB));
    BOOST_TEST(view_model.isActive(ToyField::GRANDCHILD));
    BOOST_TEST((emitted ==
                std::vector<ToyField>{ToyField::CHILD_A, ToyField::CHILD_B}));

    // disabling a parent doesn't affect whether its children are active
    emitted.clear();
    view_model.update([this]() {
        view_model.setChildFieldsEnabled(ToyField::TAB, true);
        view_model.mutableField(ToyField::CHILD_A).enabled = false;
    });
    BOOST_TEST(!view_model.isActive(ToyField::CHILD_A));
    BOOST_TEST(view_model.isActive(ToyField::GRANDCHILD));
    BOOST_TEST(view_model.isActive(ToyField::CHILD_B));
    BOOST_TEST(emitted == std::vector<ToyField>{ToyField::CHILD_B});

    // a parent must be added before its children
    BOOST_CHECK_THROW(view_model.addField(ToyField::NOT_ADDED, {.value = 0},
                                          ToyField::NOT_ADDED),
                      std::invalid_argument);
    BOOST_TEST(view_model.getFields().size() == 9);
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace sketcher
} // namespace schrodinger
