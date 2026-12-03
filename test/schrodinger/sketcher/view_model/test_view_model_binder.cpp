#define BOOST_TEST_MODULE test_view_model_binder

#include <memory>

#include <boost/test/unit_test.hpp>

#include <QAction>
#include <QButtonGroup>
#include <QComboBox>
#include <QLabel>
#include <QLineEdit>
#include <QPushButton>
#include <QRadioButton>
#include <QSignalSpy>
#include <QSpinBox>
#include <QStackedWidget>
#include <QStyle>
#include <QStyleOptionSpinBox>
#include <QTabWidget>
#include <QTest>
#include <QToolButton>
#include <QValidator>
#include <QWidget>

#include "../qapplication_required_fixture.h"
#include "schrodinger/sketcher/view_model/view_model_binder.h"
#include "schrodinger/sketcher/widget/blankable_spin_box.h"
#include "toy_view_model.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::nullopt_t)

// allow Boost to print QStrings to the log
std::ostream& operator<<(std::ostream& os, const QString& qstring)
{
    return os << qstring.toStdString();
}

namespace schrodinger
{
namespace sketcher
{

/**
 * A fixture that provides a ViewModel and a binder for it
 */
struct BinderFixture {
    ToyViewModel view_model;
    std::unique_ptr<ViewModelBinder<ToyField>> binder =
        std::make_unique<ViewModelBinder<ToyField>>(&view_model);

    /**
     * Set the enabled state, visible state, and tooltip of a field
     */
    void setFieldState(const ToyField field, const bool enabled,
                       const bool visible, const std::string& tooltip)
    {
        view_model.update([&]() {
            auto& state = view_model.mutableField(field);
            state.enabled = enabled;
            state.visible = visible;
            state.tooltip = tooltip;
        });
    }
};

/**
 * @return the clear button of a line edit with clearButtonEnabled set
 */
static QToolButton* get_clear_button(const QLineEdit& line_edit)
{
    auto* action = line_edit.findChild<QAction*>("_q_qlineeditclearaction");
    BOOST_REQUIRE(action != nullptr);
    for (auto* button : line_edit.findChildren<QToolButton*>()) {
        if (button->defaultAction() == action) {
            return button;
        }
    }
    BOOST_FAIL("Clear button not found");
    return nullptr;
}

/**
 * Wait for the fade animation of a line edit's clear button to reach the
 * given opacity. QLineEdit fades its clear button in when text is entered and
 * fades it out when the text is cleared.
 * @return whether the opacity was reached before the timeout
 */
static bool wait_for_clear_button_opacity(QToolButton* const clear_button,
                                          const qreal opacity)
{
    return QTest::qWaitFor(
        [clear_button, opacity]() {
            auto cur_opacity = clear_button->property("opacity").toReal();
            // add one to both values since qFuzzyCompare doesn't work with zero
            return qFuzzyCompare(cur_opacity + 1.0, opacity + 1.0);
        },
        /* timeout = */ 2000);
}

/**
 * Hold the mouse button down on the up arrow of a spin box, then release it
 * @return whether the spin box auto-repeated, i.e. whether it stepped more than
 * once before the timeout
 */
static bool spin_box_auto_repeats(QSpinBox& spin_box)
{
    spin_box.resize(150, 40);
    spin_box.show();
    QStyleOptionSpinBox option;
    option.initFrom(&spin_box);
    option.buttonSymbols = spin_box.buttonSymbols();
    option.frame = spin_box.hasFrame();
    option.subControls = QStyle::SC_SpinBoxFrame | QStyle::SC_SpinBoxEditField |
                         QStyle::SC_SpinBoxUp | QStyle::SC_SpinBoxDown;
    auto up_arrow = spin_box.style()
                        ->subControlRect(QStyle::CC_SpinBox, &option,
                                         QStyle::SC_SpinBoxUp, &spin_box)
                        .center();
    QSignalSpy spy(&spin_box, &QSpinBox::valueChanged);
    QTest::mousePress(&spin_box, Qt::LeftButton, Qt::NoModifier, up_arrow);
    auto auto_repeated = QTest::qWaitFor([&spy]() { return spy.count() >= 3; },
                                         /* timeout = */ 5000);
    QTest::mouseRelease(&spin_box, Qt::LeftButton, Qt::NoModifier, up_arrow);
    return auto_repeated;
}

BOOST_FIXTURE_TEST_SUITE(test_view_model_binder_suite, BinderFixture)

/**
 * Make sure that a line edit is bound to a text field in both directions,
 * including the validator
 */
BOOST_AUTO_TEST_CASE(test_bind_line_edit)
{
    view_model.setValue(ToyField::TEXT, std::string("abc"));
    QLineEdit line_edit;
    QLabel label;
    binder->bind(ToyField::TEXT, &line_edit, &label);
    BOOST_TEST(line_edit.text() == "abc");

    // widget -> ViewModel
    line_edit.setText("def");
    BOOST_TEST(view_model.getValue<std::string>(ToyField::TEXT) == "def");

    // ViewModel -> widget
    view_model.m_value_set_calls.clear();
    view_model.update(
        [this]() { view_model.setFieldValue(ToyField::TEXT, "ghi"); });
    BOOST_TEST(line_edit.text() == "ghi");
    // setText echoes the value back to the ViewModel, which ignores it since
    // the value is unchanged
    BOOST_TEST(view_model.m_value_set_calls.empty());

    // the ViewModel's validation is used
    auto validate = [&line_edit](QString text) {
        int pos = 0;
        return line_edit.validator()->validate(text, pos);
    };
    BOOST_TEST(validate("xyz") == QValidator::Acceptable);
    BOOST_TEST(validate("") == QValidator::Intermediate);
    BOOST_TEST(validate("x1") == QValidator::Invalid);

    // enabled, visible, and tooltip state
    setFieldState(ToyField::TEXT, false, false, "Some text");
    BOOST_TEST(!line_edit.isEnabled());
    BOOST_TEST(line_edit.isHidden());
    BOOST_TEST(line_edit.toolTip() == "Some text");
    BOOST_TEST(!label.isEnabled());
    BOOST_TEST(label.toolTip() == "Some text");
    setFieldState(ToyField::TEXT, true, true, "");
    BOOST_TEST(line_edit.isEnabled());
    BOOST_TEST(!line_edit.isHidden());
    BOOST_TEST(line_edit.toolTip().isEmpty());
    BOOST_TEST(label.isEnabled());
    BOOST_TEST(label.toolTip().isEmpty());
}

/**
 * Make sure that a line edit's clear button is shown and hidden when the
 * ViewModel sets and clears the text. QLineEdit uses its own textChanged
 * signal to update the clear button, so this requires that the binder not
 * block the line edit's signals.
 */
BOOST_AUTO_TEST_CASE(test_line_edit_clear_button)
{
    QLineEdit line_edit;
    line_edit.setClearButtonEnabled(true);
    binder->bind(ToyField::TEXT, &line_edit);
    auto* clear_button = get_clear_button(line_edit);
    BOOST_TEST(wait_for_clear_button_opacity(clear_button, 0.0));

    view_model.update(
        [this]() { view_model.setFieldValue(ToyField::TEXT, "abc"); });
    BOOST_TEST(line_edit.text() == "abc");
    BOOST_TEST(wait_for_clear_button_opacity(clear_button, 1.0));

    view_model.update(
        [this]() { view_model.setFieldValue(ToyField::TEXT, ""); });
    BOOST_TEST(line_edit.text().isEmpty());
    BOOST_TEST(wait_for_clear_button_opacity(clear_button, 0.0));
}

/**
 * Make sure that a spin box is bound to an int field in both directions,
 * including its range
 */
BOOST_AUTO_TEST_CASE(test_bind_spin_box)
{
    view_model.setValue(ToyField::NUMBER, 2);
    QSpinBox spin_box;
    QLabel label;
    binder->bind(ToyField::NUMBER, &spin_box, &label);
    BOOST_TEST(spin_box.value() == 2);
    BOOST_TEST(spin_box.minimum() == 0);
    BOOST_TEST(spin_box.maximum() == MAX_NUMBER);

    spin_box.setValue(4);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 4);

    view_model.setValue(ToyField::NUMBER, 7);
    BOOST_TEST(spin_box.value() == 7);

    view_model.update(
        [this]() { view_model.mutableField(ToyField::NUMBER).maximum = 5; });
    BOOST_TEST(spin_box.maximum() == 5);

    setFieldState(ToyField::NUMBER, false, false, "A number");
    BOOST_TEST(!spin_box.isEnabled());
    BOOST_TEST(spin_box.isHidden());
    BOOST_TEST(spin_box.toolTip() == "A number");
    BOOST_TEST(!label.isEnabled());
    BOOST_TEST(label.toolTip() == "A number");
}

/**
 * Make sure that a blankable spin box is bound to an optional int field in
 * both directions
 */
BOOST_AUTO_TEST_CASE(test_bind_blankable_spin_box)
{
    BlankableSpinBox spin_box;
    QLabel label;
    binder->bind(ToyField::OPTIONAL_NUMBER, &spin_box, &label);
    BOOST_TEST(spin_box.optionalValue() == std::nullopt);
    BOOST_TEST(spin_box.minimum() == -5);
    BOOST_TEST(spin_box.maximum() == 5);

    spin_box.setOptionalValue(3);
    BOOST_TEST(view_model.getValue<std::optional<int>>(
                   ToyField::OPTIONAL_NUMBER) == 3);
    spin_box.setOptionalValue(std::nullopt);
    BOOST_TEST(view_model.getValue<std::optional<int>>(
                   ToyField::OPTIONAL_NUMBER) == std::nullopt);

    view_model.setValue(ToyField::OPTIONAL_NUMBER, std::optional<int>(-2));
    BOOST_TEST(spin_box.optionalValue() == -2);
    view_model.setValue(ToyField::OPTIONAL_NUMBER, std::optional<int>());
    BOOST_TEST(spin_box.optionalValue() == std::nullopt);

    view_model.update([this]() {
        auto& state = view_model.mutableField(ToyField::OPTIONAL_NUMBER);
        state.minimum = -3;
        state.maximum = 4;
    });
    BOOST_TEST(spin_box.minimum() == -3);
    BOOST_TEST(spin_box.maximum() == 4);
    BOOST_TEST(spin_box.optionalValue() == std::nullopt);

    setFieldState(ToyField::OPTIONAL_NUMBER, false, true, "Optional");
    BOOST_TEST(!spin_box.isEnabled());
    BOOST_TEST(!spin_box.isHidden());
    BOOST_TEST(spin_box.toolTip() == "Optional");
    BOOST_TEST(!label.isEnabled());
    BOOST_TEST(label.toolTip() == "Optional");
}

/**
 * Make sure that holding the mouse button down on a bound spin box's up arrow
 * steps the spin box repeatedly. Each step changes the field's value, so the
 * binder must not call setRange in response, since QSpinBox::setRange stops
 * auto-repeat even if the range is unchanged.
 */
BOOST_AUTO_TEST_CASE(test_spin_box_auto_repeat)
{
    QSpinBox spin_box;
    binder->bind(ToyField::NUMBER, &spin_box);
    BOOST_TEST(spin_box_auto_repeats(spin_box));
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == spin_box.value());

    BlankableSpinBox blankable_spin_box;
    binder->bind(ToyField::OPTIONAL_NUMBER, &blankable_spin_box);
    BOOST_TEST(spin_box_auto_repeats(blankable_spin_box));
    BOOST_TEST(
        view_model.getValue<std::optional<int>>(ToyField::OPTIONAL_NUMBER) ==
        blankable_spin_box.optionalValue());
}

/**
 * Make sure that a combo box is populated using the field's choices, including
 * per-choice tooltips, and that it's bound in both directions
 */
BOOST_AUTO_TEST_CASE(test_bind_combo_box)
{
    QComboBox combo;
    QLabel label;
    binder->bind(ToyField::CHOICE, &combo, &label);
    BOOST_TEST(combo.count() == 3);
    for (int i = 0; i < combo.count(); ++i) {
        BOOST_TEST(combo.itemText(i).toStdString() == TOY_CHOICES[i].label);
        BOOST_TEST(combo.itemData(i).toInt() == TOY_CHOICES[i].value);
        BOOST_TEST(
            combo.itemData(i, Qt::ToolTipRole).toString().toStdString() ==
            TOY_CHOICES[i].tooltip);
    }
    BOOST_TEST(combo.currentData().toInt() == 1);
    BOOST_TEST(combo.toolTip().toStdString() == CHOICE_TOOLTIP);
    BOOST_TEST(label.toolTip().toStdString() == CHOICE_TOOLTIP);

    combo.setCurrentIndex(2);
    BOOST_TEST(view_model.getValue<int>(ToyField::CHOICE) == 3);

    view_model.setValue(ToyField::CHOICE, 2);
    BOOST_TEST(combo.currentIndex() == 1);

    // the combo box is repopulated when the choices change
    view_model.update([this]() {
        view_model.mutableField(ToyField::CHOICE).choices = {{2, "Deux"},
                                                             {4, "Quatre"}};
    });
    BOOST_TEST(combo.count() == 2);
    BOOST_TEST(combo.itemText(1) == "Quatre");
    BOOST_TEST(combo.currentText() == "Deux");

    setFieldState(ToyField::CHOICE, false, false, "");
    BOOST_TEST(!combo.isEnabled());
    BOOST_TEST(combo.isHidden());
    BOOST_TEST(!label.isEnabled());
}

/**
 * Make sure that a button group is bound to an int field in both directions,
 * and that each button uses its choice's tooltip or the field's tooltip
 */
BOOST_AUTO_TEST_CASE(test_bind_button_group)
{
    QWidget parent;
    QButtonGroup group;
    std::vector<QRadioButton*> buttons;
    for (const auto& choice : TOY_CHOICES) {
        auto* button = new QRadioButton(&parent);
        group.addButton(button, choice.value);
        buttons.push_back(button);
    }
    binder->bind(ToyField::CHOICE, &group);
    BOOST_TEST(buttons[0]->isChecked());
    BOOST_TEST(buttons[0]->toolTip() == "The first choice");
    // the second choice doesn't have a tooltip, so the field's tooltip is used
    BOOST_TEST(buttons[1]->toolTip().toStdString() == CHOICE_TOOLTIP);
    BOOST_TEST(buttons[2]->toolTip() == "The third choice");

    buttons[2]->click();
    BOOST_TEST(view_model.getValue<int>(ToyField::CHOICE) == 3);

    view_model.setValue(ToyField::CHOICE, 2);
    BOOST_TEST(buttons[1]->isChecked());
    BOOST_TEST(!buttons[2]->isChecked());

    setFieldState(ToyField::CHOICE, false, true, "New tooltip");
    for (auto* button : buttons) {
        BOOST_TEST(!button->isEnabled());
    }
    BOOST_TEST(buttons[0]->toolTip() == "The first choice");
    BOOST_TEST(buttons[1]->toolTip() == "New tooltip");
}

/**
 * Make sure that a stacked widget shows the page for the field's value
 */
BOOST_AUTO_TEST_CASE(test_bindStackedWidget)
{
    QStackedWidget stacked_widget;
    auto* page_one = new QWidget();
    auto* page_two_or_three = new QWidget();
    stacked_widget.addWidget(page_one);
    stacked_widget.addWidget(page_two_or_three);
    stacked_widget.setCurrentWidget(page_two_or_three);
    binder->bindStackedWidget(
        ToyField::CHOICE, &stacked_widget,
        {{1, page_one}, {2, page_two_or_three}, {3, page_two_or_three}});
    BOOST_TEST(stacked_widget.currentWidget() == page_one);
    view_model.setValue(ToyField::CHOICE, 3);
    BOOST_TEST(stacked_widget.currentWidget() == page_two_or_three);
    view_model.setValue(ToyField::CHOICE, 1);
    BOOST_TEST(stacked_widget.currentWidget() == page_one);
}

/**
 * Make sure that a tab's enabled, visible, and tooltip state is bound to a
 * field
 */
BOOST_AUTO_TEST_CASE(test_bindTab)
{
    QTabWidget tab_widget;
    auto* first_tab = new QWidget();
    auto* bound_tab = new QWidget();
    tab_widget.addTab(first_tab, "First");
    tab_widget.addTab(bound_tab, "Bound");
    binder->bindTab(ToyField::TAB, &tab_widget, bound_tab);
    BOOST_TEST(tab_widget.isTabEnabled(1));
    BOOST_TEST(tab_widget.isTabVisible(1));
    BOOST_TEST(tab_widget.tabToolTip(1).isEmpty());

    setFieldState(ToyField::TAB, false, false, "A tab");
    BOOST_TEST(!tab_widget.isTabEnabled(1));
    BOOST_TEST(!bound_tab->isEnabled());
    BOOST_TEST(!tab_widget.isTabVisible(1));
    BOOST_TEST(tab_widget.tabToolTip(1) == "A tab");
    // the other tab is unaffected
    BOOST_TEST(tab_widget.isTabEnabled(0));
    BOOST_TEST(tab_widget.isTabVisible(0));

    setFieldState(ToyField::TAB, true, true, "");
    BOOST_TEST(tab_widget.isTabEnabled(1));
    BOOST_TEST(bound_tab->isEnabled());
    BOOST_TEST(tab_widget.isTabVisible(1));
}

/**
 * Make sure that a widget's enabled, visible, and tooltip state is bound to a
 * field, including derived state
 */
BOOST_AUTO_TEST_CASE(test_bindWidgetState)
{
    QPushButton button;
    QLabel label;
    binder->bindWidgetState(ToyField::BUTTON, &button, &label);
    BOOST_TEST(!button.isEnabled());
    BOOST_TEST(button.toolTip().toStdString() == BUTTON_DISABLED_TOOLTIP);
    BOOST_TEST(!label.isEnabled());
    BOOST_TEST(label.toolTip().toStdString() == BUTTON_DISABLED_TOOLTIP);

    // the button is enabled when the number is positive
    view_model.setValue(ToyField::NUMBER, 1);
    BOOST_TEST(button.isEnabled());
    BOOST_TEST(button.toolTip().isEmpty());
    BOOST_TEST(label.isEnabled());
    BOOST_TEST(label.toolTip().isEmpty());

    setFieldState(ToyField::BUTTON, true, false, "");
    BOOST_TEST(button.isHidden());
}

/**
 * Make sure that getBoundWidgets reports the widgets, labels, buttons, and tabs
 * bound to each field, but not stacked widgets
 */
BOOST_AUTO_TEST_CASE(test_getBoundWidgets)
{
    QSpinBox spin_box;
    QLabel label;
    QWidget parent;
    QButtonGroup group;
    auto* button_one = new QRadioButton(&parent);
    auto* button_two = new QRadioButton(&parent);
    group.addButton(button_one, 1);
    group.addButton(button_two, 2);
    QTabWidget tab_widget;
    auto* tab = new QWidget();
    tab_widget.addTab(tab, "Tab");
    QStackedWidget stacked_widget;
    auto* page = new QWidget();
    stacked_widget.addWidget(page);
    QPushButton button;

    BOOST_TEST(binder->getBoundWidgets(ToyField::NUMBER).empty());
    binder->bind(ToyField::NUMBER, &spin_box, &label);
    binder->bind(ToyField::CHOICE, &group);
    binder->bindStackedWidget(ToyField::CHOICE, &stacked_widget, {{1, page}});
    binder->bindTab(ToyField::TAB, &tab_widget, tab);
    // a label is optional
    binder->bindWidgetState(ToyField::BUTTON, &button);

    BOOST_TEST((binder->getBoundWidgets(ToyField::NUMBER) ==
                std::vector<QWidget*>{&spin_box, &label}));
    BOOST_TEST((binder->getBoundWidgets(ToyField::CHOICE) ==
                std::vector<QWidget*>{button_one, button_two}));
    BOOST_TEST(
        (binder->getBoundWidgets(ToyField::TAB) == std::vector<QWidget*>{tab}));
    BOOST_TEST((binder->getBoundWidgets(ToyField::BUTTON) ==
                std::vector<QWidget*>{&button}));
    BOOST_TEST(binder->getBoundWidgets(ToyField::TEXT).empty());
}

/**
 * Make sure that a widget showing an out-of-range value is re-synced when the
 * ViewModel clamps the value back to the field's current value
 */
BOOST_AUTO_TEST_CASE(test_clamped_value_resync)
{
    view_model.setValue(ToyField::NUMBER, MAX_NUMBER);
    QSpinBox spin_box;
    binder->bind(ToyField::NUMBER, &spin_box);
    // allow the spin box to hold a value that's out of the field's range
    spin_box.setMaximum(2 * MAX_NUMBER);
    spin_box.setValue(MAX_NUMBER + 5);
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == MAX_NUMBER);
    BOOST_TEST(spin_box.value() == MAX_NUMBER);
    BOOST_TEST(spin_box.maximum() == MAX_NUMBER);

    view_model.setValue(ToyField::OPTIONAL_NUMBER, std::optional<int>(5));
    BlankableSpinBox blankable_spin_box;
    binder->bind(ToyField::OPTIONAL_NUMBER, &blankable_spin_box);
    blankable_spin_box.setMaximum(50);
    blankable_spin_box.setOptionalValue(20);
    BOOST_TEST(view_model.getValue<std::optional<int>>(
                   ToyField::OPTIONAL_NUMBER) == 5);
    BOOST_TEST(blankable_spin_box.optionalValue() == 5);
}

/**
 * Make sure that destroying the binder disconnects the widgets from the
 * ViewModel in both directions
 */
BOOST_AUTO_TEST_CASE(test_binder_destroyed)
{
    QLineEdit line_edit;
    QSpinBox spin_box;
    BlankableSpinBox blankable_spin_box;
    QComboBox combo;
    QWidget parent;
    QButtonGroup group;
    auto* radio_button_one = new QRadioButton(&parent);
    auto* radio_button_two = new QRadioButton(&parent);
    group.addButton(radio_button_one, 1);
    group.addButton(radio_button_two, 2);
    QPushButton button;
    binder->bind(ToyField::TEXT, &line_edit);
    binder->bind(ToyField::NUMBER, &spin_box);
    binder->bind(ToyField::OPTIONAL_NUMBER, &blankable_spin_box);
    binder->bind(ToyField::CHOICE, &combo);
    binder->bind(ToyField::CHOICE, &group);
    binder->bindWidgetState(ToyField::BUTTON, &button);
    binder.reset();

    // the validator was owned by the binder
    BOOST_TEST(line_edit.validator() == nullptr);

    // widget edits no longer reach the ViewModel
    line_edit.setText("abc");
    spin_box.setValue(3);
    blankable_spin_box.setOptionalValue(2);
    combo.setCurrentIndex(1);
    radio_button_two->click();
    BOOST_TEST(view_model.getValue<std::string>(ToyField::TEXT).empty());
    BOOST_TEST(view_model.getValue<int>(ToyField::NUMBER) == 0);
    BOOST_TEST(view_model.getValue<std::optional<int>>(
                   ToyField::OPTIONAL_NUMBER) == std::nullopt);
    BOOST_TEST(view_model.getValue<int>(ToyField::CHOICE) == 1);
    BOOST_TEST(view_model.m_value_set_calls.empty());

    // ViewModel changes no longer reach the widgets
    view_model.setValue(ToyField::TEXT, std::string("def"));
    view_model.setValue(ToyField::NUMBER, 5);
    view_model.setValue(ToyField::CHOICE, 3);
    BOOST_TEST(line_edit.text() == "abc");
    BOOST_TEST(spin_box.value() == 3);
    BOOST_TEST(combo.currentIndex() == 1);
    BOOST_TEST(radio_button_two->isChecked());
    BOOST_TEST(!button.isEnabled());
}

BOOST_AUTO_TEST_SUITE_END()

} // namespace sketcher
} // namespace schrodinger
