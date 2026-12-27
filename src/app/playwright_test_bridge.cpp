/* -------------------------------------------------------------------------
 * Playwright-only test bridge for the WebAssembly Sketcher application.
 *
 * Qt/WASM paints the entire application into a single canvas element, so
 * Playwright cannot see individual widgets or scene items in the DOM. The
 * bridge exists to close exactly that gap and no more: sketcher_get_rect()
 * resolves a selector to canvas coordinates, and the test then drives the
 * application with real Playwright mouse and keyboard events. Anything a test
 * can do with coordinates plus Playwright belongs in the JavaScript helpers,
 * not here.
 *
 * A Qt::Popup widget is painted into its own canvas element, but that element
 * is positioned over the page, so a rect mapped through global coordinates is
 * still a clickable page coordinate. Such a widget is reached with a real mouse
 * event like anything else.
 *
 * A context menu behaves the same way: the sketcher shows one with
 * QMenu::show() rather than exec(), so it does not run a nested event loop and
 * its rows are located with a "menu:" selector and clicked for real.
 *
 * A QToolButton's menu is the one exception, and sketcher_activate_action()
 * exists for it alone: Qt runs a nested event loop while such a menu is open,
 * which under Asyncify suspends the WebAssembly stack and stops any call
 * into the module from completing until the menu closes. See that function.
 *
 * Everything here is self-contained: the functions are registered with
 * JavaScript by the EMSCRIPTEN_BINDINGS block at the bottom, so no other
 * translation unit refers to them. Production UI code neither calls nor depends
 * on this interface. The bound names are underscore-prefixed to mark them
 * test-only.
 *
 * Copyright Schrodinger LLC, All Rights Reserved.
 --------------------------------------------------------------------------- */

#ifdef __EMSCRIPTEN__
#include <emscripten/bind.h>
#endif

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <QAbstractButton>
#include <QAbstractItemModel>
#include <QAbstractItemView>
#include <QAbstractSpinBox>
#include <QAction>
#include <QApplication>
#include <QBuffer>
#include <QByteArray>
#include <QComboBox>
#include <QCursor>
#include <QDialog>
#include <QDialogButtonBox>
#include <QGraphicsItem>
#include <QGraphicsScene>
#include <QGraphicsSimpleTextItem>
#include <QGraphicsView>
#include <QHeaderView>
#include <QItemSelectionModel>
#include <QJsonDocument>
#include <QJsonArray>
#include <QJsonObject>
#include <QIODevice>
#include <QLabel>
#include <QLineEdit>
#include <QLineF>
#include <QList>
#include <QMenu>
#include <QPushButton>
#include <QPoint>
#include <QPainterPath>
#include <QPlainTextEdit>
#include <QPixmap>
#include <QRect>
#include <QRectF>
#include <QSize>
#include <QString>
#include <QTableView>
#include <QTextEdit>
#include <QWidget>

#include <rdkit/GraphMol/Atom.h>
#include <rdkit/GraphMol/Bond.h>
#include <rdkit/GraphMol/Conformer.h>
#include <rdkit/GraphMol/ROMol.h>

#include "../../test/schrodinger/sketcher/shared_test_helpers.h"
#include "schrodinger/rdkit_extensions/rgroup.h"
#include "schrodinger/sketcher/molviewer/abstract_atom_or_monomer_item.h"
#include "schrodinger/sketcher/molviewer/abstract_bond_or_connector_item.h"
#include "schrodinger/sketcher/molviewer/abstract_monomer_item.h"
#include "schrodinger/sketcher/molviewer/atom_item.h"
#include "schrodinger/sketcher/molviewer/constants.h"
#include "schrodinger/sketcher/molviewer/coord_utils.h"
#include "schrodinger/sketcher/molviewer/monomer_hint_fragment_item.h"
#include "schrodinger/sketcher/molviewer/unbound_monomeric_attachment_point_item.h"
#include "schrodinger/sketcher/molviewer/scene.h"
#include "schrodinger/sketcher/sketcher_widget.h"
#include "schrodinger/sketcher/widget/multi_select_combo_box.h"
#include "schrodinger/sketcher/widget/tool_button_with_popup.h"
#include "sketcher_instance.h"

using schrodinger::sketcher::AbstractAtomOrMonomerItem;
using schrodinger::sketcher::AbstractBondOrConnectorItem;
using schrodinger::sketcher::InteractiveItemFlagType;
using schrodinger::sketcher::MultiSelectComboBox;
using schrodinger::sketcher::Scene;
using schrodinger::sketcher::SketcherWidget;
using schrodinger::sketcher::ToolButtonWithPopup;
namespace InteractiveItemFlag = schrodinger::sketcher::InteractiveItemFlag;

namespace
{

/**
 * Whether a selector addresses an atom or a bond. Monomers are addressed as
 * atoms and monomer connectors as bonds, since the model stores them as RDKit
 * atoms and bonds.
 */
enum class AtomOrBond { ATOM, BOND };

std::string to_json(const QJsonObject& object)
{
    return QJsonDocument(object).toJson(QJsonDocument::Compact).toStdString();
}

QJsonObject rect_json(const QPoint& top_left, const QSize& size,
                      const bool enabled)
{
    QJsonObject result;
    result["x"] = top_left.x();
    result["y"] = top_left.y();
    result["width"] = size.width();
    result["height"] = size.height();
    result["enabled"] = enabled;
    return result;
}

std::string rect_to_json(const QPoint& top_left, const QSize& size,
                         const bool enabled)
{
    return to_json(rect_json(top_left, size, enabled));
}

/**
 * Split a selector such as "widget:na_u_btn" or "atom:2" into its kind and
 * value. Throws if there is no ':' separator, which indicates a test bug.
 */
std::pair<std::string, std::string> split_selector(const std::string& selector)
{
    const auto separator = selector.find(':');
    if (separator == std::string::npos) {
        throw std::runtime_error(
            "playwright test bridge: malformed selector '" + selector +
            "' (expected \"<kind>:<value>\")");
    }
    return {selector.substr(0, separator), selector.substr(separator + 1)};
}

/**
 * QAction text may contain an ampersand marking its mnemonic (e.g. "Modify
 * &All"), but tests refer to actions by the name the user sees.
 */
QString without_mnemonic(QString text)
{
    text.remove('&');
    return text.simplified();
}

/**
 * Find the visible widget a user can currently reach by objectName.
 *
 * Dialogs and QWidgetActions embedded in menus can be separate top-level Qt
 * surfaces rather than children of SketcherWidget. Prefer the active popup or
 * modal, then other visible top-level surfaces, before the background sketcher
 * tree so a same-named background control cannot hide the foreground one.
 */
QWidget* find_visible_widget(SketcherWidget& sketcher, const QString& name)
{
    const auto find_visible_match = [&name](QWidget* root) -> QWidget* {
        if (root == nullptr || !root->isVisible()) {
            return nullptr;
        }
        if (root->objectName() == name) {
            return root;
        }
        for (auto* child : root->findChildren<QWidget*>(name)) {
            if (child->isVisible()) {
                return child;
            }
        }
        return nullptr;
    };
    if (auto* match = find_visible_match(QApplication::activePopupWidget())) {
        return match;
    }
    if (auto* match = find_visible_match(QApplication::activeModalWidget())) {
        return match;
    }
    for (auto* top_level : QApplication::topLevelWidgets()) {
        if (top_level == &sketcher) {
            continue;
        }
        if (auto* match = find_visible_match(top_level)) {
            return match;
        }
    }
    for (auto* widget : sketcher.findChildren<QWidget*>(name)) {
        if (widget->isVisible()) {
            return widget;
        }
    }
    return nullptr;
}

/**
 * Find the button whose popup contains the named widget, or "" if the widget
 * isn't in a popup at all.
 *
 * Many tools live in a popup that only appears while its button is pressed and
 * held, so a test that wants such a tool has to know which button to hold.
 * Deriving that from the widget tree keeps tests from carrying a hand-written
 * map of every tool to its owning button.
 *
 * Should the same objectName appear in more than one popup, this returns the
 * first owner found; name the widget unambiguously rather than relying on
 * which one that is.
 */
std::string popup_owner(SketcherWidget& sketcher, const std::string& name)
{
    const auto wanted = QString::fromStdString(name);
    for (auto* button : sketcher.findChildren<ToolButtonWithPopup*>()) {
        auto* popup = button->getPopupWidget();
        if (popup != nullptr &&
            (popup->objectName() == wanted ||
             popup->findChild<QWidget*>(wanted) != nullptr)) {
            return button->objectName().toStdString();
        }
    }
    return {};
}

/**
 * Map a point from some widget's coordinates into the sketcher's.
 *
 * This deliberately goes through global coordinates rather than using
 * QWidget::mapTo(). A Qt::Popup (or a dialog) is a separate top-level window,
 * and mapTo() only walks the widget hierarchy — for a window it accumulates
 * screen coordinates partway through and returns nonsense. Going via global
 * coordinates is correct for both cases and matches what Qt itself does for
 * independent top-level widgets.
 */
QPoint map_to_sketcher(const QWidget& widget, const SketcherWidget& sketcher,
                       const QPoint& point)
{
    return sketcher.mapFromGlobal(widget.mapToGlobal(point));
}

QGraphicsView& require_view(SketcherWidget& sketcher)
{
    // The monomer editor contains a second Sketcher. Resolve scene targets in
    // the foreground editor, retaining the outer widget as coordinate origin.
    if (auto* modal = QApplication::activeModalWidget()) {
        if (auto* editor = modal->findChild<SketcherWidget*>()) {
            auto* view = editor->findChild<QGraphicsView*>("view");
            if (view != nullptr && view->isVisible()) {
                return *view;
            }
        }
    }
    auto* view = sketcher.findChild<QGraphicsView*>("view");
    if (view == nullptr) {
        throw std::runtime_error(
            "playwright test bridge: no QGraphicsView named 'view'");
    }
    return *view;
}

Scene& require_scene(const QGraphicsView& view)
{
    auto* scene = qobject_cast<Scene*>(view.scene());
    if (scene == nullptr) {
        throw std::runtime_error(
            "playwright test bridge: the view holds no sketcher Scene");
    }
    return *scene;
}

/**
 * Find the visible Scene item for the atom or bond at the given model index, or
 * nullptr if there isn't one.
 *
 * Asking the Scene for its interactive items of the requested kind keeps
 * transient graphics — a predictive highlight shown on hover, say — from being
 * mistaken for the atom or bond itself. Every item the Scene returns for these
 * two flags derives from the corresponding abstract base, so the cast always
 * succeeds.
 */
QGraphicsItem* find_visible_item(const QGraphicsView& view,
                                 const AtomOrBond kind, const int index)
{
    const auto is_atom = kind == AtomOrBond::ATOM;
    const InteractiveItemFlagType flags =
        is_atom ? InteractiveItemFlag::ATOM_OR_MONOMER
                : InteractiveItemFlag::BOND_OR_CONNECTOR;
    for (auto* item : require_scene(view).getInteractiveItems(flags)) {
        if (!item->isVisible()) {
            continue;
        }
        const auto item_index =
            is_atom ? static_cast<AbstractAtomOrMonomerItem*>(item)
                          ->getAtom()
                          ->getIdx()
                    : static_cast<AbstractBondOrConnectorItem*>(item)
                          ->getBond()
                          ->getIdx();
        if (static_cast<int>(item_index) == index) {
            return item;
        }
    }
    return nullptr;
}

/**
 * @return the logical indices of the table's visible columns, in display order
 */
std::vector<int> get_visible_columns(const QTableView& table)
{
    std::vector<int> columns;
    const auto* header = table.horizontalHeader();
    for (int visual = 0; visual < header->count(); ++visual) {
        const int logical = header->logicalIndex(visual);
        if (!table.isColumnHidden(logical)) {
            columns.push_back(logical);
        }
    }
    return columns;
}

/**
 * Add a table's state to a widget's JSON: its "rowCount", the labels of its
 * visible column "headers" in display order, and its "selectedRow" and
 * "currentRow" (-1 if there isn't one). Individual rows are reached with a
 * "table_row:" selector, since a table may have thousands of rows.
 */
void add_table_state(const QTableView& table, QJsonObject& result)
{
    const auto* model = table.model();
    if (model == nullptr) {
        return;
    }
    result["rowCount"] = model->rowCount();
    QJsonArray headers;
    for (const int column : get_visible_columns(table)) {
        headers.append(
            model->headerData(column, Qt::Horizontal, Qt::DisplayRole)
                .toString());
    }
    result["headers"] = headers;
    int selected_row = -1;
    if (const auto* selection_model = table.selectionModel()) {
        const auto selected = selection_model->selectedRows();
        if (!selected.isEmpty()) {
            selected_row = selected.front().row();
        }
    }
    result["selectedRow"] = selected_row;
    result["currentRow"] =
        table.currentIndex().isValid() ? table.currentIndex().row() : -1;
}

/**
 * Add a combo box's state to a widget's JSON: its displayed "text" (for a
 * multi-select combo box, its checked items joined with ", ", or "Any"),
 * whether its text is "bold", whether its dropdown is "open", and its "items",
 * each with its "text", whether it's "enabled" and, for a checkable item,
 * whether it's "checked". Items of an open dropdown are reached with a
 * "combo_item:" selector.
 */
void add_combo_box_state(const QComboBox& combo_box, QJsonObject& result)
{
    const auto* multi_select =
        qobject_cast<const MultiSelectComboBox*>(&combo_box);
    result["text"] = multi_select != nullptr ? multi_select->getDisplayText()
                                             : combo_box.currentText();
    result["bold"] = combo_box.font().bold();
    result["open"] = combo_box.view()->isVisible();
    QJsonArray items;
    const auto* model = combo_box.model();
    for (int row = 0; row < combo_box.count(); ++row) {
        const auto index = model->index(row, combo_box.modelColumn());
        QJsonObject item;
        item["text"] = combo_box.itemText(row);
        item["enabled"] = index.flags().testFlag(Qt::ItemIsEnabled);
        if (index.flags().testFlag(Qt::ItemIsUserCheckable)) {
            item["checked"] =
                index.data(Qt::CheckStateRole).toInt() == Qt::Checked;
        }
        items.append(item);
    }
    result["items"] = items;
}

/**
 * Find a child widget by objectName and report its geometry and state as JSON.
 *
 * @param sketcher the widget tree to search
 * @param name the objectName to look for
 * @param visible_only if true, only a widget that is currently showing counts
 * as a match; if false, a hidden widget matches too and the result carries an
 * extra "visible" entry. Either way a visible widget is preferred when several
 * share the objectName, as documented on sketcher_get_rect(); only when none is
 * visible does a false visible_only fall back to a hidden one.
 * @return the JSON object described by sketcher_get_rect(), or "{}" if no
 * widget matches
 */
std::string widget_rect(SketcherWidget& sketcher, const std::string& name,
                        const bool visible_only)
{
    const auto object_name = QString::fromStdString(name);
    auto* widget = find_visible_widget(sketcher, object_name);
    if (widget == nullptr && !visible_only) {
        widget = sketcher.findChild<QWidget*>(object_name);
    }
    if (widget == nullptr) {
        return "{}";
    }
    auto result = rect_json(map_to_sketcher(*widget, sketcher, QPoint(0, 0)),
                            widget->size(), widget->isEnabled());
    if (!visible_only) {
        result["visible"] = widget->isVisible();
    }
    result["styleSheet"] = widget->styleSheet();
    // A label the application painted is chrome, so it is normalized the way
    // the user reads it; a value the user typed or chose is reported verbatim,
    // since a test that sets a field and reads it back has to see exactly what
    // it wrote.
    if (auto* button = qobject_cast<QAbstractButton*>(widget)) {
        result["checked"] = button->isChecked();
        result["text"] = without_mnemonic(button->text());
        result["toolTip"] = button->toolTip();
    } else if (auto* label = qobject_cast<QLabel*>(widget)) {
        result["text"] = without_mnemonic(label->text());
        result["hasPixmap"] = !label->pixmap().isNull();
    } else if (auto* combo_box = qobject_cast<QComboBox*>(widget)) {
        add_combo_box_state(*combo_box, result);
    } else if (auto* line_edit = qobject_cast<QLineEdit*>(widget)) {
        result["text"] = line_edit->text();
    } else if (auto* spin_box = qobject_cast<QAbstractSpinBox*>(widget)) {
        result["text"] = spin_box->text();
    } else if (auto* text_edit = qobject_cast<QTextEdit*>(widget)) {
        result["text"] = text_edit->toPlainText();
    } else if (auto* plain_text_edit = qobject_cast<QPlainTextEdit*>(widget)) {
        result["text"] = plain_text_edit->toPlainText();
    } else if (auto* table = qobject_cast<QTableView*>(widget)) {
        add_table_state(*table, result);
    }
    return to_json(result);
}

/**
 * Find a visible table by objectName, or nullptr if there isn't one
 */
QTableView* find_visible_table(SketcherWidget& sketcher, const QString& name)
{
    return qobject_cast<QTableView*>(find_visible_widget(sketcher, name));
}

/**
 * Resolve a "table_row:<objectName>:<row>" selector: scroll the row of the
 * named visible table into view and report the visible part of the row, plus
 * the row's "cells" (the text of its visible columns, in display order),
 * whether it is "selected" and whether it is "current".
 *
 * Scrolling is the one state change a selector makes, and only because a test
 * cannot otherwise click a row that is out of sight; Playwright's mouse wheel
 * would scroll by an unpredictable number of rows.
 *
 * @return the JSON object described by sketcher_get_rect(), or "{}" if no such
 * visible table or row exists
 * @throw std::runtime_error if the selector value is malformed
 */
std::string table_row_rect(SketcherWidget& sketcher, const std::string& value)
{
    const auto separator = value.rfind(':');
    bool is_number = false;
    const int row = separator == std::string::npos
                        ? -1
                        : QString::fromStdString(value.substr(separator + 1))
                              .toInt(&is_number);
    if (!is_number) {
        throw std::runtime_error("playwright test bridge: malformed table row "
                                 "selector '" +
                                 value + "' (expected \"<objectName>:<row>\")");
    }
    auto* table = find_visible_table(
        sketcher, QString::fromStdString(value.substr(0, separator)));
    if (table == nullptr || table->model() == nullptr || row < 0 ||
        row >= table->model()->rowCount()) {
        return "{}";
    }
    const auto* model = table->model();
    table->scrollTo(model->index(row, 0));
    QRect row_rect;
    QJsonArray cells;
    for (const int column : get_visible_columns(*table)) {
        const auto index = model->index(row, column);
        row_rect = row_rect.united(table->visualRect(index));
        cells.append(index.data().toString());
    }
    row_rect = row_rect.intersected(table->viewport()->rect());
    if (row_rect.isEmpty()) {
        return "{}";
    }
    auto result = rect_json(
        map_to_sketcher(*table->viewport(), sketcher, row_rect.topLeft()),
        row_rect.size(), table->isEnabled());
    result["cells"] = cells;
    result["selected"] = table->selectionModel() != nullptr &&
                         table->selectionModel()->isRowSelected(row);
    result["current"] =
        table->currentIndex().isValid() && table->currentIndex().row() == row;
    return to_json(result);
}

/**
 * Resolve a "combo_item:<objectName>:<text>" selector: report the row of the
 * named visible combo box's open dropdown whose text is <text>, scrolled into
 * view, with its "checked" state if it's checkable.
 *
 * Like a "table_row:" selector, scrolling is the one state change this makes.
 *
 * @return the JSON object described by sketcher_get_rect(), or "{}" if no such
 * visible combo box, open dropdown or item exists
 * @throw std::runtime_error if the selector value is malformed
 */
std::string combo_item_rect(SketcherWidget& sketcher, const std::string& value)
{
    const auto separator = value.find(':');
    if (separator == std::string::npos) {
        throw std::runtime_error("playwright test bridge: malformed combo item "
                                 "selector '" +
                                 value +
                                 "' (expected \"<objectName>:<text>\")");
    }
    auto* combo_box = qobject_cast<QComboBox*>(find_visible_widget(
        sketcher, QString::fromStdString(value.substr(0, separator))));
    if (combo_box == nullptr || !combo_box->view()->isVisible()) {
        return "{}";
    }
    const int row = combo_box->findText(
        QString::fromStdString(value.substr(separator + 1)));
    if (row < 0) {
        return "{}";
    }
    auto* view = combo_box->view();
    const auto index = combo_box->model()->index(row, combo_box->modelColumn());
    view->scrollTo(index);
    const auto rect =
        view->visualRect(index).intersected(view->viewport()->rect());
    if (rect.isEmpty()) {
        return "{}";
    }
    auto result =
        rect_json(map_to_sketcher(*view->viewport(), sketcher, rect.topLeft()),
                  rect.size(), index.flags().testFlag(Qt::ItemIsEnabled));
    result["text"] = combo_box->itemText(row);
    if (index.flags().testFlag(Qt::ItemIsUserCheckable)) {
        result["checked"] =
            index.data(Qt::CheckStateRole).toInt() == Qt::Checked;
    }
    return to_json(result);
}

/**
 * Measure a graphics item in scene coordinates and outer-canvas coordinates.
 */
QJsonObject item_geometry(const QGraphicsView& view,
                          const SketcherWidget& sketcher,
                          const QGraphicsItem& item)
{
    const auto rect =
        view.mapFromScene(item.sceneBoundingRect()).boundingRect();
    auto result =
        rect_json(map_to_sketcher(*view.viewport(), sketcher, rect.topLeft()),
                  rect.size(), item.isEnabled());
    const auto center = map_to_sketcher(*view.viewport(), sketcher,
                                        view.mapFromScene(item.scenePos()));
    result["centerX"] = center.x();
    result["centerY"] = center.y();
    result["sceneX"] = item.scenePos().x();
    result["sceneY"] = item.scenePos().y();
    const auto* text_item = dynamic_cast<const QGraphicsSimpleTextItem*>(&item);
    const auto bounds =
        text_item == nullptr
            ? item.sceneBoundingRect()
            : schrodinger::sketcher::get_label_ink_rect(*text_item);
    result["sceneBounds"] = QJsonObject{{"x", bounds.x()},
                                        {"y", bounds.y()},
                                        {"width", bounds.width()},
                                        {"height", bounds.height()}};
    result["tooltip"] = item.toolTip();
    return result;
}

/**
 * Find the Scene item for an atom or bond and report its geometry as JSON.
 *
 * Scene items are QGraphicsItems rather than QWidgets, so they can't be found
 * by objectName; their bounding rect is mapped through the View transform
 * instead.
 *
 * @param sketcher the sketcher whose Scene to search
 * @param kind whether to look for an atom or a bond
 * @param index the item's model index, as the decimal string taken from the
 * selector
 * @return the JSON object described by sketcher_get_rect(), or "{}" if no
 * visible item matches
 * @throw std::runtime_error if index isn't an integer
 */
std::string item_rect(SketcherWidget& sketcher, const AtomOrBond kind,
                      const std::string& index_string)
{
    bool is_number = false;
    const int index = QString::fromStdString(index_string).toInt(&is_number);
    if (!is_number) {
        throw std::runtime_error("playwright test bridge: '" + index_string +
                                 "' is not a valid item index");
    }
    auto& view = require_view(sketcher);
    auto* item = find_visible_item(view, kind, index);
    if (item == nullptr) {
        return "{}";
    }
    return to_json(item_geometry(view, sketcher, *item));
}

/**
 * Find the action matching name_or_text in the list of actions, or nullptr if
 * there is none.
 *
 * Most menu actions are created without an objectName, so tests usually name a
 * row by the text the user sees. An objectName match still wins over a text
 * match anywhere in the list, so that a test naming a specific action can't be
 * captured by an unrelated one whose label happens to collide.
 */
QAction* find_action(const QList<QAction*>& actions,
                     const QString& name_or_text)
{
    const QString wanted = without_mnemonic(name_or_text);
    QAction* by_text = nullptr;
    for (auto* action : actions) {
        if (action->objectName() == name_or_text) {
            return action;
        }
        if (by_text == nullptr && without_mnemonic(action->text()) == wanted) {
            by_text = action;
        }
    }
    return by_text;
}

/**
 * Resolve a row of one open QMenu.
 *
 * Reading action geometry is only safe once the popup is actually visible; Qt
 * has not laid the rows out before that, and on WASM touching a menu's
 * internals mid-show aborts the runtime.
 *
 * @param menu the menu to search
 * @param sketcher the widget the returned coordinates are relative to
 * @param name_or_text the row's objectName or its visible text
 * @return the JSON object described by sketcher_get_rect(), or an empty string
 * — not the "{}" that the bound functions return — if this menu is closed or
 * has no such row, so that menu_rect() can tell "no match here" from a match
 * and go on to the next menu
 */
std::string action_rect_in_menu(const QMenu& menu,
                                const SketcherWidget& sketcher,
                                const QString& name_or_text)
{
    if (!menu.isVisible()) {
        return {};
    }
    auto* action = find_action(menu.actions(), name_or_text);
    if (action == nullptr) {
        return {};
    }
    const QRect rect = menu.actionGeometry(action);
    if (rect.isEmpty()) {
        return {};
    }
    return rect_to_json(map_to_sketcher(menu, sketcher, rect.topLeft()),
                        rect.size(), action->isEnabled());
}

/**
 * Resolve a "menu:<objectName or text>" selector against whichever menus are
 * open, or "{}" if none of them has a matching row.
 *
 * The active popup is tried first. With a submenu open Qt reports the deepest
 * one, which is both the menu a human pointer event would reach next and the
 * disambiguation this needs, since the same label can appear at more than one
 * level of a nested menu.
 */
std::string menu_rect(SketcherWidget& sketcher, const std::string& value)
{
    const auto name_or_text = QString::fromStdString(value);
    if (auto* active =
            qobject_cast<QMenu*>(QApplication::activePopupWidget())) {
        if (const auto result =
                action_rect_in_menu(*active, sketcher, name_or_text);
            !result.empty()) {
            return result;
        }
    }
    for (auto* menu : sketcher.findChildren<QMenu*>()) {
        if (const auto result =
                action_rect_in_menu(*menu, sketcher, name_or_text);
            !result.empty()) {
            return result;
        }
    }
    return "{}";
}

/**
 * Locate the foreground modal or one of its standard buttons. This avoids
 * assuming button order or fractional positions in nested dialog canvases.
 */
std::string dialog_rect(SketcherWidget& sketcher, const std::string& value)
{
    auto* dialog = qobject_cast<QDialog*>(QApplication::activeModalWidget());
    if (dialog == nullptr) {
        return "{}";
    }
    QWidget* target = dialog;
    if (value != "title") {
        const auto standard = value == "OK"       ? QDialogButtonBox::Ok
                              : value == "Cancel" ? QDialogButtonBox::Cancel
                                                  : QDialogButtonBox::NoButton;
        target = nullptr;
        for (auto* box : dialog->findChildren<QDialogButtonBox*>()) {
            if (auto* button = box->button(standard);
                button != nullptr && button->isVisible()) {
                target = button;
                break;
            }
        }
    }
    if (target == nullptr) {
        return "{}";
    }
    auto result = rect_json(map_to_sketcher(*target, sketcher, QPoint()),
                            target->size(), target->isEnabled());
    result["text"] = dialog->windowTitle();
    return to_json(result);
}

} // namespace

// The functions below deliberately have external linkage even though nothing
// else refers to them: the EMSCRIPTEN_BINDINGS block is compiled out on desktop
// builds, and file-local functions would then trip -Wunused-function under
// -Werror. Compiling them everywhere means the non-WASM CI jobs still catch
// errors here.

/**
 * Resolve an object selector to its position and size on the canvas, as
 * {"x":…, "y":…, "width":…, "height":…, "enabled":…}. Coordinates are relative
 * to the sketcher widget's top-left corner, which is also the top-left of the
 * WASM canvas, so tests can use them directly as page coordinates.
 *
 * Supported selectors:
 *
 *   "widget:<objectName>"  a visible QWidget, by its Qt objectName
 *   "state:<objectName>"   the same, but matching a hidden widget too
 *   "atom:<index>"         an atom of the current molecule, by model index
 *   "bond:<index>"         a bond of the current molecule, by model index
 *   "menu:<name or text>"  a row of an open context menu, by objectName or text
 *   "dialog:title"         foreground modal geometry and displayed title
 *   "dialog:OK/Cancel"     a visible standard button in the foreground modal
 *   "table_row:<objectName>:<row>"
 *                          a row of a visible table, scrolled into view, with
 *                          its "cells", "selected" and "current" state
 *   "combo_item:<objectName>:<text>"
 *                          an item of a visible combo box's open dropdown, by
 *                          its text, scrolled into view, with its "checked"
 *                          state if it's checkable
 *
 * Use "widget:" to find something to click, since only a visible widget can be
 * clicked. Use "state:" to ask whether a control is checked or enabled when it
 * may be out of sight, such as a tool inside a closed popup; it adds "visible"
 * to the result.
 *
 * Several widgets may share an objectName, and a visible one is deliberately
 * preferred: it is the only match "widget:" can return, and it is the one a
 * "state:" query means when a duplicate happens to be showing. "state:" falls
 * back to the first widget in the tree only when none of them is visible, so a
 * test that has to distinguish two same-named widgets should name them
 * unambiguously rather than rely on which one it gets.
 *
 * A widget of either kind whose text the user can read also reports it as
 * "text": a button's or label's text, a combo box's current item, or the
 * contents of a line edit or spin box. Text the application painted is reported
 * the way it appears on screen, with any mnemonic ampersand and surrounding
 * whitespace removed, while a value the user typed or chose is reported
 * verbatim. Every widget reports its Qt "styleSheet" so a test can verify a
 * user-visible state conveyed by styling; a button additionally reports
 * "checked" and "toolTip", a label reports "hasPixmap" (whether it shows an
 * image, such as a structure preview), a table reports "rowCount", "headers",
 * "selectedRow" and "currentRow", and a combo box reports "bold", "open" and
 * "items" (see add_combo_box_state()). A multi-select combo box's "text" is
 * the text it displays rather than its current item.
 *
 * A "menu:" selector only resolves while the menu is on screen, so open the
 * menu first. It does not reach a QToolButton's menu, which cannot be open and
 * queried at the same time; use sketcher_activate_action() for those rows.
 *
 * Monomers are addressed as "atom" and monomer connectors as "bond", since the
 * model stores them as RDKit atoms and bonds. Every atom has a non-empty
 * bounding rect even when its label isn't painted (an unlabeled carbon, say),
 * because the rect is built from the predictive highlighting path, so the
 * returned rect is always a usable click target.
 *
 * Model indices are indices into the molecule returned by
 * SketcherWidget::getRDKitMolecule(). That molecule is a plain copy of the one
 * the scene items are built from, so the indices agree; note that this is the
 * order the structure was built in, not the canonical order a format like
 * SMILES may renumber to on export.
 *
 * Returns "{}" when nothing matches: for every selector but "state:" that means
 * nothing visible matches, since there is no coordinate a test could click.
 * "enabled" reports whether Qt would accept a click there; Playwright applies
 * that check automatically to real DOM elements but has no way to do so for
 * something painted into a canvas.
 *
 * Throws std::runtime_error for a malformed selector or an unrecognized kind,
 * which indicates the test needs to be updated.
 */
std::string sketcher_get_rect(const std::string& selector)
{
    const auto [kind, value] = split_selector(selector);
    auto& sketcher = get_sketcher_instance();
    if (kind == "widget" || kind == "state") {
        return widget_rect(sketcher, value, kind == "widget");
    }
    if (kind == "atom" || kind == "bond") {
        return item_rect(sketcher,
                         kind == "atom" ? AtomOrBond::ATOM : AtomOrBond::BOND,
                         value);
    }
    if (kind == "menu") {
        return menu_rect(sketcher, value);
    }
    if (kind == "dialog") {
        return dialog_rect(sketcher, value);
    }
    if (kind == "table_row") {
        return table_row_rect(sketcher, value);
    }
    if (kind == "combo_item") {
        return combo_item_rect(sketcher, value);
    }
    throw std::runtime_error(
        "playwright test bridge: unrecognized selector kind '" + kind +
        "' (expected 'widget', 'state', 'atom', 'bond', 'menu', 'dialog', "
        "'table_row', or 'combo_item')");
}

/**
 * Inspect the actual text items on hint connectors, including the shared
 * H-bond label. A hint hides copies of its existing endpoints at their original
 * scene positions; match those copies to the model's visible monomer items to
 * identify the connection's owners. Return every match so overlapping monomers
 * cannot silently attribute a hint to the wrong owner.
 */
static QJsonArray inspect_hint_connections(const QGraphicsView& view,
                                           const SketcherWidget& sketcher,
                                           const Scene& scene)
{
    using namespace schrodinger::sketcher;
    QJsonArray connections;
    const auto monomers =
        scene.getInteractiveItems(InteractiveItemFlag::MONOMER);
    for (const auto* item : scene.items()) {
        const auto* hint = dynamic_cast<const MonomerHintFragmentItem*>(item);
        if (hint == nullptr || !hint->isVisible()) {
            continue;
        }
        QJsonArray owners;
        QJsonArray labels;
        for (const auto* child : hint->childItems()) {
            if (const auto* label =
                    dynamic_cast<const QGraphicsSimpleTextItem*>(child);
                label != nullptr && label->isVisible()) {
                auto result = item_geometry(view, sketcher, *label);
                result["text"] = label->text();
                labels.append(result);
            }
            const auto* endpoint =
                dynamic_cast<const AbstractMonomerItem*>(child);
            if (endpoint == nullptr || endpoint->isVisible()) {
                continue;
            }
            for (const auto* monomer : monomers) {
                if (!monomer->isVisible() ||
                    QLineF(endpoint->scenePos(), monomer->scenePos()).length() >
                        1e-6) {
                    continue;
                }
                const auto index = static_cast<int>(
                    static_cast<const AbstractMonomerItem*>(monomer)
                        ->getAtom()
                        ->getIdx());
                if (!owners.contains(index)) {
                    owners.append(index);
                }
            }
        }
        if (!labels.isEmpty()) {
            connections.append(
                QJsonObject{{"owners", owners}, {"labels", labels}});
        }
    }
    return connections;
}

/**
 * Inspect rendered scene geometry and visible hover attachments, without
 * changing the model or creating items. Positions in scene coordinates allow
 * layout comparisons independent of viewport fitting. Page coordinates are
 * measured from the outer Sketcher, including for items in the modal editor.
 */
std::string sketcher_inspect_scene()
{
    using namespace schrodinger::sketcher;
    auto& sketcher = get_sketcher_instance();
    auto& view = require_view(sketcher);
    auto& scene = require_scene(view);
    QJsonArray atoms;
    const auto atom_items =
        scene.getInteractiveItems(InteractiveItemFlag::ATOM_OR_MONOMER);
    for (const auto* item : atom_items) {
        if (!item->isVisible()) {
            continue;
        }
        const auto* atom =
            static_cast<const AbstractAtomOrMonomerItem*>(item)->getAtom();
        auto result = item_geometry(view, sketcher, *item);
        result["index"] = static_cast<int>(atom->getIdx());
        result["element"] = QString::fromStdString(atom->getSymbol());
        if (const auto number =
                schrodinger::rdkit_extensions::get_r_group_number(atom)) {
            result["rgroup"] = static_cast<int>(*number);
        }
        if (dynamic_cast<const AbstractMonomerItem*>(item) != nullptr) {
            result["label"] =
                QString::fromStdString(get_monomer_res_name(atom));
        }
        if (const auto* atom_item = dynamic_cast<const AtomItem*>(item)) {
            result["chiralityText"] = atom_item->getChiralityLabelText();
            result["valenceError"] = atom_item->valenceErrorIsVisible();
        }
        atoms.append(result);
    }
    QJsonArray attachments;
    for (const auto* item : scene.items()) {
        if (!item->isVisible() ||
            item->type() != UnboundMonomericAttachmentPointItem::Type) {
            continue;
        }
        const auto* attachment =
            static_cast<const UnboundMonomericAttachmentPointItem*>(item);
        const auto* parent =
            dynamic_cast<const AbstractAtomOrMonomerItem*>(item->parentItem());
        if (parent == nullptr) {
            continue;
        }
        auto result = item_geometry(view, sketcher, *item);
        const auto& point = attachment->getAttachmentPoint();
        result["owner"] = static_cast<int>(parent->getAtom()->getIdx());
        result["name"] = QString::fromStdString(point.model_name);
        result["text"] = QString::fromStdString(point.display_name);
        const auto bounds = item->boundingRect();
        // boundingRect includes the line under the bead. Pick a point that
        // actually belongs to the interactive hover area outside the bead.
        QPointF hit;
        qreal farthest = -1.0;
        for (int row = 0; row < 9; ++row) {
            for (int column = 0; column < 9; ++column) {
                const auto candidate = item->mapToScene(QPointF(
                    bounds.left() + bounds.width() * (column + 0.5) / 9.0,
                    bounds.top() + bounds.height() * (row + 0.5) / 9.0));
                const auto distance =
                    QLineF(parent->scenePos(), candidate).length();
                if (distance > farthest &&
                    attachment->withinHoverArea(candidate)) {
                    hit = candidate;
                    farthest = distance;
                }
            }
        }
        const auto page_hit =
            map_to_sketcher(*view.viewport(), sketcher, view.mapFromScene(hit));
        result["hitX"] = page_hit.x();
        result["hitY"] = page_hit.y();
        attachments.append(result);
    }
    QJsonArray connectors;
    for (const auto* item :
         scene.getInteractiveItems(InteractiveItemFlag::BOND_OR_CONNECTOR)) {
        if (!item->isVisible()) {
            continue;
        }
        const auto* bond_item =
            static_cast<const AbstractBondOrConnectorItem*>(item);
        const auto* bond = bond_item->getBond();
        auto result = item_geometry(view, sketcher, *item);
        result["index"] = static_cast<int>(bond->getIdx());
        result["start"] = static_cast<int>(bond->getBeginAtomIdx());
        result["end"] = static_cast<int>(bond->getEndAtomIdx());
        const auto& conformer = bond->getOwningMol().getConformer();
        QJsonArray endpoints;
        for (const auto index :
             {bond->getBeginAtomIdx(), bond->getEndAtomIdx()}) {
            const auto point = to_scene_xy(conformer.getAtomPos(index));
            endpoints.append(QJsonObject{{"x", point.x()}, {"y", point.y()}});
        }
        // Model coordinates describe bead spacing. Arrowheads can offset the
        // painted line, so use the item's existing midpoint for hover events.
        result["modelLine"] = endpoints;
        const auto midpoint = item->mapToScene(bond_item->getMidpoint());
        const auto page_midpoint = map_to_sketcher(*view.viewport(), sketcher,
                                                   view.mapFromScene(midpoint));
        result["hitX"] = page_midpoint.x();
        result["hitY"] = page_midpoint.y();
        QJsonArray crossings;
        const auto path = item->mapToScene(item->shape());
        for (const auto* atom_item : atom_items) {
            const auto index =
                static_cast<const AbstractAtomOrMonomerItem*>(atom_item)
                    ->getAtom()
                    ->getIdx();
            if (index == bond->getBeginAtomIdx() ||
                index == bond->getEndAtomIdx()) {
                continue;
            }
            // The hit shape is wider than the painted connector. Test only
            // deep interiors of other beads; endpoint routing is checked by
            // the visual regressions, without mistaking its halo for ink.
            const auto rect = atom_item->boundingRect();
            const QRectF interior(rect.center().x() - rect.width() * 0.15,
                                  rect.center().y() - rect.height() * 0.15,
                                  rect.width() * 0.3, rect.height() * 0.3);
            QPainterPath interior_path;
            interior_path.addPolygon(atom_item->mapToScene(interior));
            if (path.intersects(interior_path)) {
                crossings.append(static_cast<int>(index));
            }
        }
        result["crossedOtherInteriors"] = crossings;
        connectors.append(result);
    }
    QJsonArray attachment_labels;
    for (const auto* item : scene.items()) {
        const auto* label = dynamic_cast<const QGraphicsSimpleTextItem*>(item);
        const auto* parent = item->parentItem();
        // StandardSceneToolBase owns bound AP labels in its hint-level group.
        // Unbound APs and fragment hints have their own distinct item types.
        if (label != nullptr && label->isVisible() && parent != nullptr &&
            parent->type() == QGraphicsItemGroup::Type &&
            parent->zValue() == static_cast<qreal>(ZOrder::HINT)) {
            auto result = item_geometry(view, sketcher, *label);
            result["text"] = label->text();
            attachment_labels.append(result);
        }
    }
    QJsonObject popup;
    if (auto* surface = QApplication::activePopupWidget()) {
        popup = rect_json(map_to_sketcher(*surface, sketcher, QPoint()),
                          surface->size(), true);
        QJsonArray buttons;
        for (auto* button : surface->findChildren<QAbstractButton*>()) {
            if (!button->isVisible()) {
                continue;
            }
            auto state = rect_json(map_to_sketcher(*button, sketcher, QPoint()),
                                   button->size(), button->isEnabled());
            state["text"] = button->text();
            state["name"] = button->objectName();
            state["checked"] = button->isChecked();
            buttons.append(state);
        }
        popup["buttons"] = buttons;
        if (auto* menu = qobject_cast<QMenu*>(surface)) {
            QJsonArray actions;
            for (const auto* action : menu->actions()) {
                if (action->isVisible()) {
                    actions.append(action->isSeparator()
                                       ? QStringLiteral("<separator>")
                                       : without_mnemonic(action->text()));
                }
            }
            popup["actions"] = actions;
        }
    }
    return to_json(
        {{"atoms", atoms},
         {"attachments", attachments},
         {"hintConnections", inspect_hint_connections(view, sketcher, scene)},
         {"connectors", connectors},
         {"attachmentLabels", attachment_labels},
         {"popup", popup}});
}

/**
 * Return the actual View cursor image. Browser screenshots omit cursors, so
 * cursor-hint certification compares this displayed pixmap directly instead.
 */
std::string sketcher_get_cursor_png()
{
    const auto& view = require_view(get_sketcher_instance());
    QByteArray bytes;
    QBuffer buffer(&bytes);
    buffer.open(QIODevice::WriteOnly);
    view.cursor().pixmap().save(&buffer, "PNG");
    return bytes.toBase64().toStdString();
}

/**
 * Trigger a menu action by objectName or visible text, without opening the menu
 * it belongs to. Mnemonic ampersands are ignored when comparing text.
 *
 * This exists because a menu row cannot be clicked the way every other control
 * can. The menu belongs to a QToolButton, and Qt runs a nested event loop for
 * as long as that menu is open. Qt/WASM is built with Asyncify, so that nested
 * loop leaves the WebAssembly stack suspended, and no further call into the
 * module completes until the menu closes — sketcher_get_rect() included. A test
 * therefore cannot ask where a menu row is while the menu is showing, which
 * leaves triggering the action directly as the only way to reach it.
 *
 * Note what this gives up: the menu never opens, so nothing here covers the
 * menu's own layout or hit-testing, only the action's effect. Controls outside
 * a menu — including those in Qt::Popup widgets, which do not run a nested
 * event loop — should still be clicked with real mouse events.
 *
 * Throws std::runtime_error if nothing matches, or if the match is disabled.
 * Triggering skips the enabled check a real mouse event goes through, so
 * refusing here keeps a test from passing against a row the user could not have
 * activated.
 */
void sketcher_activate_action(const std::string& name_or_text)
{
    auto& sketcher = get_sketcher_instance();
    auto* action = find_action(sketcher.findChildren<QAction*>(),
                               QString::fromStdString(name_or_text));
    if (action == nullptr) {
        throw std::runtime_error(
            "playwright test bridge: no action found matching '" +
            name_or_text + "'");
    }
    if (!action->isEnabled()) {
        throw std::runtime_error("playwright test bridge: action '" +
                                 name_or_text + "' is disabled");
    }
    action->trigger();
}

/**
 * Return the objectName of the button whose popup holds the named widget, or an
 * empty string if it isn't in a popup.
 *
 * A test uses this to find the button it has to press and hold before a tool
 * becomes visible and clickable.
 */
std::string sketcher_get_popup_owner(const std::string& name)
{
    return popup_owner(get_sketcher_instance(), name);
}

#ifdef __EMSCRIPTEN__
// A second bindings block alongside the one in main.cpp; embind allows any
// number of them as long as each has a distinct name. This object file is
// linked directly into the executable rather than through a static library, so
// the registrations always run.
EMSCRIPTEN_BINDINGS(sketcher_playwright_test_bridge)
{
    emscripten::function("_sketcher_get_rect", &sketcher_get_rect);
    emscripten::function("_sketcher_inspect_scene", &sketcher_inspect_scene);
    emscripten::function("_sketcher_get_cursor_png", &sketcher_get_cursor_png);
    emscripten::function("_sketcher_activate_action",
                         &sketcher_activate_action);
    emscripten::function("_sketcher_get_popup_owner",
                         &sketcher_get_popup_owner);
}
#endif
