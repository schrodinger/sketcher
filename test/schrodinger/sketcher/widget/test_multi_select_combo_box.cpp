#define BOOST_TEST_MODULE test_multi_select_combo_box
#include <boost/test/unit_test.hpp>

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include <QAbstractItemView>
#include <QApplication>
#include <QCheckBox>
#include <QFontMetrics>
#include <QGuiApplication>
#include <QImage>
#include <QMouseEvent>
#include <QScopeGuard>
#include <QScrollBar>
#include <QSignalBlocker>
#include <QSignalSpy>
#include <QStandardItemModel>
#include <QStyle>
#include <QStyleFactory>
#include <QStyleHints>
#include <QStyleOptionComboBox>
#include <QTest>
#include <QVBoxLayout>
#include <QWindow>

#include "../test_common.h"
#include "schrodinger/sketcher/widget/multi_select_combo_box.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);

namespace schrodinger
{
namespace sketcher
{

/**
 * Set a global value until the returned guard is destroyed, which restores the
 * old value even if a BOOST_REQUIRE fails
 * @param old_value The current value
 * @param new_value The value to set
 * @param set A function that sets the value
 */
template <typename Value, typename Setter> [[nodiscard]] static auto
set_temporarily(Value old_value, Value new_value, Setter set)
{
    set(new_value);
    return qScopeGuard([old_value, set]() { set(old_value); });
}

/**
 * Enable or disable the given UI effect until the returned guard is destroyed.
 * Note that QApplication::isEffectEnabled() reports every effect as disabled
 * while Qt::UI_General is disabled, so set any other effect before setting
 * Qt::UI_General.
 */
[[nodiscard]] static auto set_effect_enabled_temporarily(Qt::UIEffect effect,
                                                         bool enabled)
{
    return set_temporarily(QApplication::isEffectEnabled(effect), enabled,
                           [effect](bool value) {
                               QApplication::setEffectEnabled(effect, value);
                           });
}

/**
 * Set the double-click interval, in milliseconds, until the returned guard is
 * destroyed
 */
[[nodiscard]] static auto set_double_click_interval_temporarily(int interval)
{
    auto* style_hints = QGuiApplication::styleHints();
    return set_temporarily(style_hints->mouseDoubleClickInterval(), interval,
                           [style_hints](int value) {
                               style_hints->setMouseDoubleClickInterval(value);
                           });
}

/**
 * A double-click interval that no press in these tests lasts for
 */
static const int LONG_DOUBLE_CLICK_INTERVAL_MS = 60 * 60 * 1000;

class TestMultiSelectComboBox : public MultiSelectComboBox
{
  public:
    using MultiSelectComboBox::m_dropdown_opened_by_press;
};

/**
 * A visible multi-select combo box with three items, whose data is 1, 2 and
 * 4
 */
struct ComboFixture {
    ComboFixture()
    {
        combo.addItem("Peptide", 1);
        combo.addItem("Nucleic acid", 2);
        combo.addItem("Structure", 4);
        combo.show();
    }

    ~ComboFixture()
    {
        combo.hidePopup();
    }

    /**
     * Click the given item in the open dropdown with the given button
     */
    void clickItem(int row, Qt::MouseButton button = Qt::LeftButton)
    {
        auto* view = combo.view();
        BOOST_REQUIRE(view->isVisible());
        QTest::mouseClick(
            view->viewport(), button, Qt::NoModifier,
            view->visualRect(combo.model()->index(row, 0)).center());
        QApplication::processEvents();
    }

    /**
     * Move the mouse over the given item in the open dropdown
     */
    void hoverItem(int row)
    {
        auto* view = combo.view();
        BOOST_REQUIRE(view->isVisible());
        auto* viewport = view->viewport();
        const auto pos =
            view->visualRect(combo.model()->index(row, 0)).center();
        QMouseEvent move(QEvent::MouseMove, pos, viewport->mapToGlobal(pos),
                         Qt::NoButton, Qt::NoButton, Qt::NoModifier);
        QApplication::sendEvent(viewport, &move);
    }

    /**
     * Press the given key in the open dropdown
     */
    void pressKey(Qt::Key key, Qt::KeyboardModifiers modifiers = {})
    {
        auto* view = combo.view();
        BOOST_REQUIRE(view->isVisible());
        QTest::keyClick(view, key, modifiers);
    }

    /**
     * @return The rows that the dropdown highlights
     */
    std::vector<int> getHighlightedRows()
    {
        std::vector<int> rows;
        for (const auto& index :
             combo.view()->selectionModel()->selectedIndexes()) {
            rows.push_back(index.row());
        }
        return rows;
    }

    /**
     * @return The dropdown's current row, which keyboard input applies to
     */
    int getCurrentRow()
    {
        return combo.view()->currentIndex().row();
    }

    std::vector<bool> getCheckStates()
    {
        std::vector<bool> states;
        for (int row = 0; row < combo.count(); ++row) {
            states.push_back(combo.isItemChecked(row));
        }
        return states;
    }

    TestMultiSelectComboBox combo;
};

/**
 * Added items are checkable and unchecked, and the display text joins the
 * checked items in item order, or reads "Any" when all are checked or "None"
 * when none are
 */
BOOST_AUTO_TEST_CASE(display_text)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    for (int row = 0; row < combo.count(); ++row) {
        auto flags = combo.model()->index(row, 0).flags();
        BOOST_TEST(flags.testFlag(Qt::ItemIsUserCheckable));
        BOOST_TEST(!combo.isItemChecked(row));
    }
    BOOST_TEST(combo.getDisplayText() == "None");
    combo.setItemChecked(2, true);
    combo.setItemChecked(0, true);
    BOOST_TEST(combo.getDisplayText() == "Peptide, Structure");
    combo.setItemChecked(1, true);
    BOOST_TEST(combo.getDisplayText() == "Any");
    combo.setItemChecked(0, false);
    BOOST_TEST(combo.getDisplayText() == "Nucleic acid, Structure");
    // the display text never comes from the current item
    BOOST_TEST(combo.currentText() == "Peptide");

    // there's room for the widest text that can be displayed
    const auto metrics = combo.fontMetrics();
    BOOST_TEST(combo.sizeHint().width() >
               metrics.horizontalAdvance("Nucleic acid, Structure"));
}

/**
 * The data API checks exactly the given items and reports them in item order,
 * emitting the change signal once per call
 */
BOOST_AUTO_TEST_CASE(checked_data)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    QSignalSpy spy(&combo, &MultiSelectComboBox::checkedItemsChanged);
    combo.setCheckedData({4, 1});
    BOOST_TEST(spy.count() == 1);
    BOOST_CHECK(combo.checkedData() == (QList<QVariant>{1, 4}));
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{true, false, true}),
               boost::test_tools::per_element());

    // no change, no signal
    combo.setCheckedData({1, 4});
    BOOST_TEST(spy.count() == 1);

    combo.setCheckedData({2});
    BOOST_TEST(spy.count() == 2);
    BOOST_CHECK(combo.checkedData() == (QList<QVariant>{2}));

    // programmatic single-item changes emit the signal too, unless blocked
    combo.setItemChecked(0, true);
    BOOST_TEST(spy.count() == 3);
    {
        QSignalBlocker blocker(&combo);
        combo.setItemChecked(0, false);
    }
    BOOST_TEST(spy.count() == 3);
    BOOST_TEST(!combo.isItemChecked(0));
}

/**
 * Clicking an item in the dropdown toggles it and keeps the dropdown open. A
 * press and release on different rows doesn't toggle anything, nor does a
 * click on a disabled item.
 */
BOOST_AUTO_TEST_CASE(click_toggles)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    QSignalSpy spy(&combo, &MultiSelectComboBox::checkedItemsChanged);
    combo.showPopup();
    auto* view = combo.view();
    BOOST_REQUIRE(view->isVisible());

    fixture.clickItem(1);
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{false, true, false}),
               boost::test_tools::per_element());
    BOOST_TEST(spy.count() == 1);
    BOOST_TEST(view->isVisible());
    fixture.clickItem(0);
    fixture.clickItem(1);
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{true, false, false}),
               boost::test_tools::per_element());
    BOOST_TEST(spy.count() == 3);
    BOOST_TEST(view->isVisible());

    // press on one row and release on another
    auto center = [&](int row) {
        return view->visualRect(combo.model()->index(row, 0)).center();
    };
    QTest::mousePress(view->viewport(), Qt::LeftButton, Qt::NoModifier,
                      center(1));
    QTest::mouseRelease(view->viewport(), Qt::LeftButton, Qt::NoModifier,
                        center(2));
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{true, false, false}),
               boost::test_tools::per_element());
    BOOST_TEST(view->isVisible());

    // a disabled item can't be toggled
    auto* model = qobject_cast<QStandardItemModel*>(combo.model());
    BOOST_REQUIRE(model != nullptr);
    model->item(2)->setEnabled(false);
    fixture.clickItem(2);
    BOOST_TEST(!combo.isItemChecked(2));
    BOOST_TEST(view->isVisible());
}

/**
 * Only the left button toggles items: clicking an item with another button
 * neither toggles it nor closes the dropdown, and doesn't keep a later left
 * click from toggling it
 */
BOOST_AUTO_TEST_CASE(other_buttons_dont_toggle)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    QSignalSpy spy(&combo, &MultiSelectComboBox::checkedItemsChanged);
    combo.showPopup();
    auto* view = combo.view();
    BOOST_REQUIRE(view->isVisible());

    for (auto button : {Qt::RightButton, Qt::MiddleButton}) {
        BOOST_TEST_CONTEXT("button: " << static_cast<int>(button))
        {
            fixture.clickItem(1, button);
            BOOST_TEST(spy.count() == 0);
            BOOST_TEST(fixture.getCheckStates() ==
                           (std::vector<bool>{false, false, false}),
                       boost::test_tools::per_element());
            BOOST_TEST(view->isVisible());
        }
    }
    fixture.clickItem(1);
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{false, true, false}),
               boost::test_tools::per_element());
    BOOST_TEST(view->isVisible());
}

/**
 * A combo box in a popup, as in the monomer database filter popup, that
 * receives mouse events through the popup's window so that they go through
 * Qt's routing, as real mouse events do. (QTest's QWidget overloads instead
 * send events straight to the given widget.) Since the press lands on the
 * combo box before the dropdown opens, Qt forwards the moves and the release
 * that follow it to the dropdown.
 */
struct PopupComboFixture {
    PopupComboFixture(const QString& style_name) :
        style(QStyleFactory::create(style_name))
    {
        BOOST_REQUIRE(style != nullptr);
        auto& combo = fixture.combo;
        combo.setStyle(style.get());
        // Leave room below the combo box so that every mouse event is within
        // the popup's window, as QTest expects
        auto* layout = new QVBoxLayout(&popup);
        layout->addWidget(&combo);
        layout->addStretch();
        popup.resize(300, 300);
        popup.show();
        BOOST_REQUIRE(QTest::qWaitForWindowExposed(&popup));
    }

    /**
     * Press the button on the combo box and wait for its dropdown to open,
     * which may be animated
     */
    void pressCombo()
    {
        auto& combo = fixture.combo;
        pressAt(getComboGlobalPos());
        BOOST_REQUIRE(
            QTest::qWaitFor([&combo]() { return combo.view()->isVisible(); }));
    }

    void pressAt(const QPoint& global_pos)
    {
        QTest::mousePress(popup.windowHandle(), Qt::LeftButton, Qt::NoModifier,
                          toPopupPos(global_pos));
    }

    void moveTo(const QPoint& global_pos)
    {
        QTest::mouseMove(popup.windowHandle(), toPopupPos(global_pos));
    }

    void releaseAt(const QPoint& global_pos)
    {
        QTest::mouseRelease(popup.windowHandle(), Qt::LeftButton,
                            Qt::NoModifier, toPopupPos(global_pos));
    }

    QPoint getComboGlobalPos()
    {
        auto& combo = fixture.combo;
        return combo.mapToGlobal(combo.rect().center());
    }

    QPoint getRowGlobalPos(int row)
    {
        auto* view = fixture.combo.view();
        return view->viewport()->mapToGlobal(
            view->visualRect(fixture.combo.model()->index(row, 0)).center());
    }

    /**
     * @return The row of the item in the open dropdown at the given position,
     * or -1 if there's none
     */
    int getRowAt(const QPoint& global_pos)
    {
        auto* view = fixture.combo.view();
        return view->indexAt(view->viewport()->mapFromGlobal(global_pos)).row();
    }

    QPoint toPopupPos(const QPoint& global_pos)
    {
        return popup.windowHandle()->mapFromGlobal(global_pos);
    }

    // Declared before the combo box so that they outlive it
    std::unique_ptr<QStyle> style;
    QWidget popup{nullptr, Qt::Popup};
    ComboFixture fixture;
};

/**
 * Pressing on the combo box, dragging into the dropdown and releasing over an
 * item toggles that item and keeps the dropdown open. This also works when the
 * style animates the dropdown open, as the Windows styles do on Windows, in
 * which case the dropdown isn't visible yet when the press has been handled.
 */
BOOST_AUTO_TEST_CASE(press_drag_release_toggles)
{
    // Fusion opens the dropdown over the combo box, which isn't animated
    for (QString style_name : {"Fusion", "Windows"}) {
        BOOST_TEST_CONTEXT("style: " << style_name.toStdString())
        {
            const bool animate = style_name != "Fusion";
            auto restore_combo_effect =
                set_effect_enabled_temporarily(Qt::UI_AnimateCombo, animate);
            auto restore_general_effect =
                set_effect_enabled_temporarily(Qt::UI_General, animate);
            PopupComboFixture popup_fixture(style_name);
            auto& fixture = popup_fixture.fixture;
            auto& combo = fixture.combo;

            popup_fixture.pressCombo();
            popup_fixture.moveTo(popup_fixture.getRowGlobalPos(1));
            popup_fixture.moveTo(popup_fixture.getRowGlobalPos(2));
            popup_fixture.releaseAt(popup_fixture.getRowGlobalPos(2));
            BOOST_TEST(fixture.getCheckStates() ==
                           (std::vector<bool>{false, false, true}),
                       boost::test_tools::per_element());
            BOOST_TEST(combo.view()->isVisible());
            // later clicks in the dropdown work as usual
            fixture.clickItem(0);
            BOOST_TEST(fixture.getCheckStates() ==
                           (std::vector<bool>{true, false, true}),
                       boost::test_tools::per_element());
            BOOST_TEST(combo.view()->isVisible());
        }
    }
}

/**
 * The release that ends a quick click on the combo box doesn't toggle the item
 * that the dropdown opened under the cursor, unless the button was held for
 * longer than the double-click interval
 */
BOOST_AUTO_TEST_CASE(press_release_without_drag)
{
    // Fusion opens the dropdown with an item under the cursor
    PopupComboFixture popup_fixture("Fusion");
    auto& fixture = popup_fixture.fixture;
    auto& combo = fixture.combo;
    auto* view = combo.view();
    const auto press_global_pos = popup_fixture.getComboGlobalPos();

    {
        // Make sure that the click is quick however long it takes
        auto restore_interval = set_double_click_interval_temporarily(
            LONG_DOUBLE_CLICK_INTERVAL_MS);
        popup_fixture.pressCombo();
        const int row_under_press = popup_fixture.getRowAt(press_global_pos);
        BOOST_REQUIRE(row_under_press >= 0);
        popup_fixture.releaseAt(press_global_pos);
        BOOST_TEST(!combo.isItemChecked(row_under_press));
        BOOST_TEST(view->isVisible());
        combo.hidePopup();
    }

    {
        auto restore_interval = set_double_click_interval_temporarily(1);
        popup_fixture.pressCombo();
        const int row_under_press = popup_fixture.getRowAt(press_global_pos);
        BOOST_REQUIRE(row_under_press >= 0);
        QTest::qWait(10);
        popup_fixture.releaseAt(press_global_pos);
        BOOST_TEST(combo.isItemChecked(row_under_press));
        BOOST_TEST(view->isVisible());
    }
}

/**
 * As in QComboBox, once the mouse has moved over the dropdown far enough away
 * from the press that opened it, releasing the button over an item toggles
 * that item, even if the mouse then moved back to where it was pressed and the
 * button was held for less than the double-click interval
 */
BOOST_AUTO_TEST_CASE(press_drag_away_and_back_toggles)
{
    auto restore_interval =
        set_double_click_interval_temporarily(LONG_DOUBLE_CLICK_INTERVAL_MS);
    // Fusion opens the dropdown with an item under the cursor
    PopupComboFixture popup_fixture("Fusion");
    auto& fixture = popup_fixture.fixture;
    auto& combo = fixture.combo;
    const auto press_global_pos = popup_fixture.getComboGlobalPos();

    popup_fixture.pressCombo();
    const int row_under_press = popup_fixture.getRowAt(press_global_pos);
    BOOST_REQUIRE(row_under_press >= 0);
    const int other_row = row_under_press == 0 ? combo.count() - 1 : 0;
    const auto other_global_pos = popup_fixture.getRowGlobalPos(other_row);
    BOOST_REQUIRE((other_global_pos - press_global_pos).manhattanLength() >=
                  QGuiApplication::styleHints()->startDragDistance());
    popup_fixture.moveTo(other_global_pos);
    popup_fixture.moveTo(press_global_pos);
    popup_fixture.releaseAt(press_global_pos);
    std::vector<bool> expected(static_cast<std::size_t>(combo.count()), false);
    expected[row_under_press] = true;
    BOOST_TEST(fixture.getCheckStates() == expected,
               boost::test_tools::per_element());
    BOOST_TEST(combo.view()->isVisible());
}

/**
 * Releasing the button that opened the dropdown ends the press, wherever the
 * release lands. With a style that opens the dropdown below the combo box,
 * such as Windows, the release that ends a quick click lands on the combo box,
 * so Qt delivers it to the dropdown's container once the dropdown is open, or
 * to the combo box itself while the dropdown is still animating open.
 */
BOOST_AUTO_TEST_CASE(opening_press_ends_on_release_outside_dropdown)
{
    // Keep the dropdown's container from closing the dropdown in response to
    // the release however long the click takes
    auto restore_interval =
        set_double_click_interval_temporarily(LONG_DOUBLE_CLICK_INTERVAL_MS);
    for (bool animate : {false, true}) {
        BOOST_TEST_CONTEXT("animate: " << animate)
        {
            auto restore_combo_effect =
                set_effect_enabled_temporarily(Qt::UI_AnimateCombo, animate);
            auto restore_general_effect =
                set_effect_enabled_temporarily(Qt::UI_General, animate);
            PopupComboFixture popup_fixture("Windows");
            auto& combo = popup_fixture.fixture.combo;
            const auto press_global_pos = popup_fixture.getComboGlobalPos();

            popup_fixture.pressAt(press_global_pos);
            BOOST_TEST(combo.m_dropdown_opened_by_press);
            // An animated dropdown isn't open yet
            BOOST_REQUIRE(combo.view()->isVisible() == !animate);
            popup_fixture.releaseAt(press_global_pos);
            BOOST_TEST(!combo.m_dropdown_opened_by_press);
            BOOST_TEST(QTest::qWaitFor(
                [&combo]() { return combo.view()->isVisible(); }));
            BOOST_TEST(!combo.m_dropdown_opened_by_press);
        }
    }
}

/**
 * Space toggles the current item, keeps the dropdown open and highlights the
 * current item, so that the next Up or Down moves the highlight. Escape
 * closes the dropdown.
 */
BOOST_AUTO_TEST_CASE(space_toggles)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.showPopup();
    auto* view = combo.view();
    BOOST_REQUIRE(view->isVisible());
    BOOST_TEST(fixture.getHighlightedRows().empty());

    fixture.pressKey(Qt::Key_Space);
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{true, false, false}),
               boost::test_tools::per_element());
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{0},
               boost::test_tools::per_element());
    BOOST_TEST(view->isVisible());

    fixture.pressKey(Qt::Key_Down);
    BOOST_TEST(fixture.getCurrentRow() == 1);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{1},
               boost::test_tools::per_element());
    fixture.pressKey(Qt::Key_Space);
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{true, true, false}),
               boost::test_tools::per_element());
    BOOST_TEST(view->isVisible());

    fixture.pressKey(Qt::Key_Escape);
    BOOST_TEST(!view->isVisible());
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{true, true, false}),
               boost::test_tools::per_element());
}

/**
 * The dropdown opens with no highlight. The first Up or Down highlights the
 * current item without moving it, and later ones move the highlight.
 */
BOOST_AUTO_TEST_CASE(arrows_move_highlight)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.showPopup();
    BOOST_TEST(fixture.getHighlightedRows().empty());
    BOOST_TEST(fixture.getCurrentRow() == 0);

    fixture.pressKey(Qt::Key_Down);
    BOOST_TEST(fixture.getCurrentRow() == 0);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{0},
               boost::test_tools::per_element());
    fixture.pressKey(Qt::Key_Down);
    fixture.pressKey(Qt::Key_Down);
    BOOST_TEST(fixture.getCurrentRow() == 2);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{2},
               boost::test_tools::per_element());
    fixture.pressKey(Qt::Key_Up);
    BOOST_TEST(fixture.getCurrentRow() == 1);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{1},
               boost::test_tools::per_element());
    // navigating doesn't check anything
    BOOST_TEST(combo.checkedData().isEmpty());

    // reopening keeps the current item but hides the highlight until the next
    // key press, and the keypad's arrows behave like the main ones
    combo.hidePopup();
    combo.showPopup();
    BOOST_TEST(fixture.getHighlightedRows().empty());
    BOOST_TEST(fixture.getCurrentRow() == 1);
    fixture.pressKey(Qt::Key_Up, Qt::KeypadModifier);
    BOOST_TEST(fixture.getCurrentRow() == 1);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{1},
               boost::test_tools::per_element());
    fixture.pressKey(Qt::Key_Up, Qt::KeypadModifier);
    BOOST_TEST(fixture.getCurrentRow() == 0);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{0},
               boost::test_tools::per_element());
}

/**
 * Hovering over an item highlights it and makes it current, so that Space
 * toggles it and the first Up or Down moves away from it
 */
BOOST_AUTO_TEST_CASE(hover_highlights)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.showPopup();
    fixture.hoverItem(2);
    BOOST_TEST(fixture.getCurrentRow() == 2);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{2},
               boost::test_tools::per_element());
    fixture.pressKey(Qt::Key_Space);
    BOOST_TEST(fixture.getCheckStates() ==
                   (std::vector<bool>{false, false, true}),
               boost::test_tools::per_element());
    fixture.pressKey(Qt::Key_Up);
    BOOST_TEST(fixture.getCurrentRow() == 1);
    BOOST_TEST(fixture.getHighlightedRows() == std::vector<int>{1},
               boost::test_tools::per_element());

    // a hover highlight from before the dropdown closed doesn't reappear
    combo.hidePopup();
    combo.showPopup();
    BOOST_TEST(fixture.getHighlightedRows().empty());
}

/**
 * Enter and Return toggle the current item and close the dropdown, unless the
 * item is disabled
 */
BOOST_AUTO_TEST_CASE(enter_toggles_and_closes)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    auto* view = combo.view();
    combo.showPopup();
    fixture.pressKey(Qt::Key_Down);
    fixture.pressKey(Qt::Key_Down);
    BOOST_REQUIRE(fixture.getCurrentRow() == 1);
    std::vector<bool> expected{false, false, false};
    for (const auto& [key, modifiers] :
         std::vector<std::pair<Qt::Key, Qt::KeyboardModifiers>>{
             {Qt::Key_Enter, Qt::NoModifier},
             {Qt::Key_Return, Qt::NoModifier},
             {Qt::Key_Enter, Qt::KeypadModifier}}) {
        BOOST_TEST_CONTEXT("key=" << key << " modifiers=" << modifiers.toInt())
        {
            if (!view->isVisible()) {
                combo.showPopup();
            }
            fixture.pressKey(key, modifiers);
            expected[1] = !expected[1];
            BOOST_TEST(fixture.getCheckStates() == expected,
                       boost::test_tools::per_element());
            BOOST_TEST(!view->isVisible());
        }
    }

    // a disabled item can't be toggled, so the dropdown stays open
    auto* model = qobject_cast<QStandardItemModel*>(combo.model());
    BOOST_REQUIRE(model != nullptr);
    model->item(1)->setEnabled(false);
    combo.showPopup();
    BOOST_REQUIRE(fixture.getCurrentRow() == 1);
    fixture.pressKey(Qt::Key_Return);
    BOOST_TEST(fixture.getCheckStates() == expected,
               boost::test_tools::per_element());
    BOOST_TEST(view->isVisible());
}

/**
 * The user can uncheck the last checked item, which leaves no items checked,
 * and can then check another item
 */
BOOST_AUTO_TEST_CASE(uncheck_last_item)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.setCheckedData({2});
    combo.showPopup();
    fixture.clickItem(1);
    BOOST_TEST(combo.checkedData().isEmpty());
    BOOST_TEST(combo.getDisplayText() == "None");
    BOOST_TEST(combo.view()->isVisible());
    fixture.clickItem(0);
    BOOST_CHECK(combo.checkedData() == (QList<QVariant>{1}));
    BOOST_TEST(combo.getDisplayText() == "Peptide");
    combo.view()->setCurrentIndex(combo.model()->index(0, 0));
    QTest::keyClick(combo.view(), Qt::Key_Space);
    BOOST_TEST(combo.checkedData().isEmpty());
    combo.hidePopup();
}

/**
 * The dropdown leaves space above its first item and below its last item, and
 * is tall enough to show every item without scrolling
 */
BOOST_AUTO_TEST_CASE(dropdown_padding)
{
    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.showPopup();
    auto* view = combo.view();
    BOOST_REQUIRE(view->isVisible());
    const auto first_rect = view->visualRect(combo.model()->index(0, 0));
    const auto last_rect =
        view->visualRect(combo.model()->index(combo.count() - 1, 0));
    BOOST_TEST(first_rect.top() > 0);
    BOOST_TEST(last_rect.bottom() < view->viewport()->height() - 1);
    BOOST_TEST(view->verticalScrollBar()->maximum() == 0);
}

/**
 * With a style that draws the dropdown like a menu, such as Fusion (which the
 * WASM build uses), the space around the items has the same color as the
 * items' background
 */
BOOST_AUTO_TEST_CASE(dropdown_spacing_matches_item_background)
{
    // Declared before the fixture so that the style outlives the combo box
    std::unique_ptr<QStyle> fusion_style(QStyleFactory::create("Fusion"));
    BOOST_REQUIRE(fusion_style != nullptr);
    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.setStyle(fusion_style.get());
    QStyleOptionComboBox option;
    option.initFrom(&combo);
    BOOST_REQUIRE(
        fusion_style->styleHint(QStyle::SH_ComboBox_Popup, &option, &combo));
    combo.showPopup();
    auto* view = combo.view();
    BOOST_REQUIRE(view->isVisible());
    const auto first_rect = view->visualRect(combo.model()->index(0, 0));
    const auto second_rect = view->visualRect(combo.model()->index(1, 0));
    const auto last_rect =
        view->visualRect(combo.model()->index(combo.count() - 1, 0));
    BOOST_REQUIRE(first_rect.top() > 0);
    BOOST_REQUIRE(first_rect.left() > 0);
    BOOST_REQUIRE(second_rect.top() > first_rect.bottom() + 1);
    BOOST_REQUIRE(last_rect.bottom() < view->viewport()->height() - 1);

    // QImage::pixel() takes device pixels rather than logical pixels
    const auto image = view->viewport()->grab().toImage();
    const qreal ratio = view->viewport()->devicePixelRatioF();
    auto color_at = [&image, ratio](int x, int y) {
        return image.pixel(qRound(x * ratio), qRound(y * ratio));
    };
    // Sample the middle of each row, which is past the checkboxes. The top row
    // of an item's pixels is above its checkbox and text.
    const int viewport_width = view->viewport()->width();
    const int x = viewport_width / 2;
    const auto item_color = color_at(x, first_rect.top());
    BOOST_TEST(color_at(x, first_rect.top() - 1) == item_color);
    BOOST_TEST(color_at(x, (first_rect.bottom() + second_rect.top()) / 2) ==
               item_color);
    BOOST_TEST(color_at(x, last_rect.bottom() + 1) == item_color);
    BOOST_TEST(color_at(first_rect.left() - 1, first_rect.top()) == item_color);
    BOOST_TEST(color_at(viewport_width - 1, first_rect.top()) == item_color);
}

/**
 * The horizontal layout of an unchecked checkbox and the text to its right, in
 * device pixels
 */
struct CheckboxLayout {
    // The space between the left edge of the image and the checkbox
    int left_margin = -1;
    int width = -1;
    // The space between the checkbox and its text
    int text_gap = -1;
};

/**
 * Measure the leftmost unchecked checkbox in the given rows of a Fusion-style
 * image, and the text to its right. The checkbox's outline is darker than both
 * the background and the checkbox's interior, and the text is darker still.
 */
static CheckboxLayout measure_checkbox(const QImage& image, int top, int bottom)
{
    const int OUTLINE_GRAY_THRESHOLD = 215;
    const int TEXT_GRAY_THRESHOLD = 128;
    const int center_y = (top + bottom) / 2;
    auto is_outline = [&](int x) {
        return qGray(image.pixel(x, center_y)) < OUTLINE_GRAY_THRESHOLD;
    };
    auto is_text_column = [&](int x) {
        for (int y = top; y <= bottom; ++y) {
            if (qGray(image.pixel(x, y)) < TEXT_GRAY_THRESHOLD) {
                return true;
            }
        }
        return false;
    };
    const int width = image.width();
    int x = 0;
    auto skip_while = [&x, width](auto predicate, bool value) {
        while (x < width && predicate(x) == value) {
            ++x;
        }
    };
    skip_while(is_outline, false);
    const int left = x;
    skip_while(is_outline, true);
    skip_while(is_outline, false); // the interior
    skip_while(is_outline, true);
    const int right = x - 1;
    skip_while(is_text_column, false);
    CheckboxLayout layout;
    if (x < width) {
        layout.left_margin = left;
        layout.width = right - left + 1;
        layout.text_gap = x - right - 1;
    }
    return layout;
}

/**
 * With a style that draws the dropdown like a menu, such as Fusion (which the
 * WASM build uses), the dropdown's checkboxes are the same size as a
 * QCheckBox's, and are no further from the left edge of the dropdown than from
 * their text
 */
BOOST_AUTO_TEST_CASE(dropdown_checkbox_layout)
{
    // Declared before the widgets so that the style outlives them
    std::unique_ptr<QStyle> fusion_style(QStyleFactory::create("Fusion"));
    BOOST_REQUIRE(fusion_style != nullptr);
    QCheckBox check_box("Nucleic acid");
    check_box.setStyle(fusion_style.get());
    check_box.adjustSize();
    const auto check_box_image = check_box.grab().toImage();
    const auto expected =
        measure_checkbox(check_box_image, 0, check_box_image.height() - 1);
    BOOST_REQUIRE(expected.width > 0);

    ComboFixture fixture;
    auto& combo = fixture.combo;
    combo.setStyle(fusion_style.get());
    combo.showPopup();
    auto* view = combo.view();
    BOOST_REQUIRE(view->isVisible());
    const auto image = view->viewport()->grab().toImage();
    const qreal ratio = view->viewport()->devicePixelRatioF();
    // The second item is unchecked
    const auto rect = view->visualRect(combo.model()->index(1, 0));
    const auto layout = measure_checkbox(image, qRound(rect.top() * ratio),
                                         qRound(rect.bottom() * ratio));
    BOOST_TEST(layout.width == expected.width);
    BOOST_TEST(layout.text_gap > 0);
    BOOST_TEST(layout.left_margin <= layout.text_gap);
}

} // namespace sketcher
} // namespace schrodinger
