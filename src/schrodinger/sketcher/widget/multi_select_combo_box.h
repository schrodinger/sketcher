#pragma once

#include <QComboBox>
#include <QElapsedTimer>
#include <QList>
#include <QPointF>
#include <QString>
#include <QVariant>

#include "schrodinger/sketcher/definitions.h"

class QKeyEvent;
class QMouseEvent;
class QStandardItemModel;

namespace schrodinger
{
namespace sketcher
{

/**
 * A combo box that lets the user check any number of its items.
 *
 * Every item added to the combo box (e.g. with addItem() or addItems()) is
 * user-checkable and starts unchecked. Clicking an item in the dropdown, or
 * pressing Space on it, toggles it and keeps the dropdown open. Pressing the
 * mouse button on the combo box, dragging into the dropdown and releasing over
 * an item also toggles that item and keeps the dropdown open. Pressing Enter
 * or Return toggles the item and closes the dropdown. Escape or a click
 * outside the dropdown closes it.
 *
 * The dropdown highlights the item that keyboard input applies to, i.e. the
 * view's current item, by selecting it. Since the current item isn't
 * meaningful to the user when several items are checked, the dropdown opens
 * with no highlight. Hovering over an item highlights it and makes it current,
 * and pressing Space or a navigation key highlights the current item. The
 * first press of Up or Down only reveals the highlight, without moving it.
 *
 * The combo box displays its checked items joined with ", " in item order,
 * "Any" when every item is checked, or "None" when no item is checked. The
 * current index is not used.
 */
class SKETCHER_API MultiSelectComboBox : public QComboBox
{
    Q_OBJECT
  public:
    MultiSelectComboBox(QWidget* parent = nullptr);

    /**
     * Check exactly the items whose Qt::UserRole data is in the given list,
     * and uncheck all others. This emits checkedItemsChanged() at most once.
     */
    void setCheckedData(const QList<QVariant>& data);

    /**
     * @return The Qt::UserRole data of the checked items, in item order
     */
    QList<QVariant> checkedData() const;

    /**
     * Check or uncheck the item at the given index
     */
    void setItemChecked(int index, bool checked);

    /**
     * @return Whether the item at the given index is checked
     */
    bool isItemChecked(int index) const;

    /**
     * @return The text that the combo box displays: the checked items' text
     * joined with ", ", "Any" if every item is checked, or "None" if no item
     * is checked
     */
    QString getDisplayText() const;

    /**
     * Overridden QComboBox method: make room for the widest text that the
     * combo box can display
     */
    QSize sizeHint() const override;

    /**
     * Overridden QComboBox methods: clear any highlight in the dropdown when
     * it opens and any hover highlight when it closes
     */
    void showPopup() override;
    void hidePopup() override;

  signals:
    /**
     * Emitted whenever an item is checked or unchecked, whether by the user or
     * programmatically
     */
    void checkedItemsChanged();

  protected:
    /**
     * Overridden QObject method: toggle items in the dropdown in response to
     * clicks, press-drag-releases and key presses without closing it
     */
    bool eventFilter(QObject* watched, QEvent* event) override;

    /**
     * Overridden QComboBox method: if the press opens the dropdown, remember
     * where and when, so that releasing the button over an item can toggle it.
     * Qt forwards the moves and the release that follow the press to the
     * dropdown.
     */
    void mousePressEvent(QMouseEvent* event) override;

    /**
     * Overridden QComboBox method: paint the display text instead of the
     * current item's text
     */
    void paintEvent(QPaintEvent* event) override;

  private:
    /**
     * Toggle the item at the given row in response to the user, unless the
     * item is disabled
     *
     * @return Whether the item was toggled
     */
    bool toggleItemByUser(int row);

    /**
     * Respond to a key press in the dropdown
     *
     * @return Whether the key press was handled, in which case the view
     * shouldn't also handle it
     */
    bool handleDropdownKeyPress(QKeyEvent* event);

    /**
     * Respond to a mouse button release in the dropdown's viewport
     */
    void handleDropdownMouseRelease(QMouseEvent* event);

    /**
     * Determine whether the given mouse event qualifies as the release of a
     * press-drag-release interaction with the combo box. This is used to
     * determine whether we should toggle the check state of the item under the
     * cursor.
     * @param event the mouse release event that corresponds to the end of the
     * mouse press that opened the popup
     * @return Whether the mouse release qualifies as a press-drag-release
     * rather than a normal mouse click.  As in QComboBox, this will be true if
     * either of the following conditions are met:
     *   - the mouse moved far enough away from where it was pressed (~10
     *     pixels)
     *   - the button was held for longer than the double-click interval
     *
     * Without these checks, clicking to open the combo box would inadvertently
     * trigger the combo box item that appears under the cursor. This is
     * relevant on platforms where the combo box's popup is drawn over the combo
     * box (e.g. WASM), as opposed to platforms where the pop up is always
     * positioned beneath the combo box, such as Windows.
     */
    bool isDragRelease(QMouseEvent* event) const;

    /**
     * @return Whether the dropdown's current item is highlighted, i.e.
     * selected
     */
    bool isCurrentItemHighlighted() const;

    /**
     * Highlight the dropdown's current item by selecting it
     */
    void highlightCurrentItem();

    /**
     * Fill the dropdown, including the spacing around each item, with the
     * menu's window color if the style draws the dropdown like a menu, such
     * as Fusion, or with the view's base color otherwise. The items have no
     * background of their own, since they're drawn like items in a list view
     * rather than like menu items.
     */
    void updateDropdownBackground();

    /**
     * Make newly added items checkable and unchecked
     */
    void onRowsInserted(const QModelIndex& parent, int first, int last);

    /**
     * Emit checkedItemsChanged() if the check state changed
     */
    void onDataChanged(const QModelIndex& top_left,
                       const QModelIndex& bottom_right,
                       const QList<int>& roles);

    /**
     * Clear the dropdown's hover highlight
     */
    void clearHoverHighlight();

    QStandardItemModel* m_model = nullptr;
    // The row that a mouse press in the dropdown landed on, or -1
    int m_pressed_row = -1;
    // Whether a left button press on the combo box is being handled
    bool m_handling_left_press = false;
    // Whether a press on the combo box opened the dropdown and its button
    // hasn't been released yet. This doesn't check whether the dropdown is
    // visible, since a style may animate the dropdown open, in which case it
    // isn't visible until the animation finishes.
    bool m_dropdown_opened_by_press = false;
    // The global position of the press that opened the dropdown
    QPointF m_opening_press_pos;
    // Started by the press that opened the dropdown
    QElapsedTimer m_opening_press_timer;
    // Whether checkedItemsChanged() is suppressed during a batch update
    bool m_suppress_changed_signal = false;
    // Whether a check state changed while checkedItemsChanged() was suppressed
    bool m_changed_while_suppressed = false;
};

} // namespace sketcher
} // namespace schrodinger
