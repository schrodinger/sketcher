#pragma once

#include <QComboBox>
#include <QPoint>
#include <QRect>
#include <QSize>

#include "schrodinger/sketcher/definitions.h"

class QAbstractButton;
class QButtonGroup;
class QPicture;
class QPixmap;

namespace schrodinger
{
namespace sketcher
{

/**
 * Render a picture centered in a transparent pixmap, preserving its aspect
 * ratio.
 * @param picture The picture to render
 * @param target_size The pixmap size in device-independent pixels
 * @param device_pixel_ratio The ratio of physical to device-independent pixels
 * @return The rendered pixmap, or a null pixmap if the picture or target size
 * is empty
 */
SKETCHER_API QPixmap render_picture_to_pixmap(const QPicture& picture,
                                              const QSize& target_size,
                                              qreal device_pixel_ratio);

/**
 * Convenience function for either checking a specific button or unchecking all
 * buttons in a group.
 *
 * Specifically, supply a button pointer and a button group. If the button
 * pointer is `nullptr`, then uncheck every button in the group. Otherwise,
 * check the button.
 *
 * @param button A button belonging to `group`, or `nullptr`
 * @param group A button group containing `button`
 */
void SKETCHER_API check_button_or_uncheck_group(QAbstractButton* button,
                                                QButtonGroup* group);

/**
 * Add an event filter to a button's asynchronous popup to suppress replay of
 * dismissing mouse presses and clear the button's hover and pressed state (but
 * not checked state) when the popup hides. Suppressing replay makes dismissal
 * behave the same on all platforms: a click outside the popup only closes it,
 * so clicking the button doesn't reopen the popup on release and clicking the
 * canvas doesn't also act on the canvas. Clearing the button state handles
 * dismissal paths that do not deliver a mouse leave event to the button, such
 * as losing window focus.
 *
 * Note that the popup owns the event filter.
 */
void SKETCHER_API configure_button_popup(QAbstractButton* button,
                                         QWidget* popup);

/**
 * Calculate the position that moves a rectangle the minimum distance needed to
 * fit inside the given bounds. If the rectangle is larger than the bounds, its
 * top-left corner is kept inside the bounds and the unavoidable overflow
 * extends past the right and bottom edges.
 *
 * @param rect The rectangle to move, e.g. a window's frame geometry
 * @param bounds The area that the rectangle should fit inside
 * @return The new top-left position for the rectangle
 */
SKETCHER_API QPoint clamp_position_to_bounds(const QRect& rect,
                                             const QRect& bounds);

/**
 * Calculate where to show a popup next to an anchor. The popup's left edge is
 * aligned with the anchor's left edge, and the popup is placed:
 *   1. below the anchor, if it fits;
 *   2. otherwise above the anchor, if it fits;
 *   3. otherwise on whichever side has more room.
 * Finally, the position is clamped to the bounds (see
 * clamp_position_to_bounds()).
 *
 * @param popup_size The size of the popup
 * @param anchor_rect The anchor's geometry, in the same coordinates as bounds
 * @param bounds The area that the popup should fit inside
 * @return The top-left position for the popup
 */
SKETCHER_API QPoint calc_popup_position(const QSize& popup_size,
                                        const QRect& anchor_rect,
                                        const QRect& bounds);

/**
 * Calculate the largest height that a popup can have while still fitting
 * either below or above an anchor, i.e. the room on whichever side of the
 * anchor has more room. A popup that is no taller than this is placed without
 * overlapping the anchor by calc_popup_position().
 *
 * @param anchor_rect The anchor's geometry, in the same coordinates as bounds
 * @param bounds The area that the popup should fit inside
 * @return The maximum popup height
 */
SKETCHER_API int calc_max_popup_height(const QRect& anchor_rect,
                                       const QRect& bounds);

/**
 * @return The widget's geometry in global coordinates
 */
SKETCHER_API QRect get_global_geometry(const QWidget* widget);

/**
 * @return The area that a popup anchored to the given widget should fit
 * inside, which is the available geometry of the anchor's screen. (On WASM
 * builds, each canvas is its own screen.)
 */
SKETCHER_API QRect get_popup_bounds(const QWidget* anchor);

/**
 * Show a popup next to an anchor widget, positioned using
 * calc_popup_position() within get_popup_bounds(). This only positions the
 * popup; it never resizes it.
 *
 * @param popup The popup to show, which must be a top-level widget (e.g. a
 * Qt::Popup)
 * @param anchor The widget to show the popup next to, e.g. the button that
 * opened it
 */
SKETCHER_API void show_popup_next_to_widget(QWidget* popup, QWidget* anchor);

/**
 * Move a popup next to an anchor widget at its current size, positioned using
 * calc_popup_position() within get_popup_bounds(), e.g. to keep an open popup
 * next to an anchor that moved
 *
 * @param popup The popup to move, which must be a top-level widget
 * @param anchor The widget to move the popup next to
 */
SKETCHER_API void move_popup_next_to_widget(QWidget* popup, QWidget* anchor);

/**
 * Switch the combo box to the entry with the specified Qt.UserRole data
 *
 * Note that this method is intentionally defined in the header so that the
 * template can be specialized in other files.
 */
template <typename T>
static void set_combo_box_data(QComboBox* const combo, T data)
{
    auto variant = QVariant::fromValue(data);
    combo->setCurrentIndex(combo->findData(variant));
};

} // namespace sketcher
} // namespace schrodinger
