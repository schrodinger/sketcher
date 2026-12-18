#pragma once

#include <cstddef>
#include <memory>
#include <optional>
#include <vector>

#include <boost/signals2/connection.hpp>
#include <QMetaObject>
#include <QPointer>

#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/model/monomer_database_filter.h"
#include "schrodinger/sketcher/widget/sketcher_view_with_wasm_outline_fix.h"

class QMenu;
class QModelIndex;
class QRect;
class QTimer;

namespace Ui
{
class MonomerDatabasePopup;
}

namespace schrodinger
{
namespace sketcher
{

enum class MonomerToolType;
enum class MonomerType;

/**
 * Check the component type as well as the polymer for a menu mutation.
 */
bool matches_mutation_type(const rdkit_extensions::MonomerInfo& info,
                           MonomerType type);
class MonomerDatabaseFilterPopup;
class MonomerDatabaseTableModel;
class SketcherModel;

/**
 * A popup for searching the monomer database and choosing a monomer from it.
 *
 * The table lists:
 *   - core monomers that aren't native: both core monomers with no natural
 *     analog (e.g. capping groups) and non-native analogs such as dA
 *   - custom monomer except those that shadow a native core monomer (i.e
 *     has the same symbol and polymer type)
 *
 * The contents of the table can be filtered and sorted without re-reading the
 * database. Note that choosing a core non-native analog from the table
 * activates it through its standard monomer button, rather than as the database
 * monomer (see MonomerToolWidget::activatePopupMonomer()). In other words,
 * selecting dA in the table will activate the A button and change it to display
 * dA instead of activating the monomer database button.
 *
 * The popup has two modes, which are fixed while it's open:
 *  - In tool mode (no canvas selection), changing rows with the mouse or
 *    keyboard switches the scene tool to the row's monomer.
 *  - In mutation mode (canvas selection), clicking on a row mutates all
 *    selected monomers to match the clicked monomer.  With the keyboard, the up
 *    and down arrows move the table's current row but don't trigger a mutation.
 *    Hitting Enter, Return, or Space mutate all selected monomers to match the
 *    monomer of the table's current row.
 *
 * The popup closes itself if a canvas selection appears or disappears while
 * it's open.
 *
 * A table row is selected only when there's no canvas selection, the model's
 * active draw tool is either the current page's database monomer or a standard
 * monomer button, and that tool's monomer is in the table (e.g. dA when the A
 * button shows dA).
 *
 * The right-hand pane describes the filter and shows the atomistic structure of
 * the relevant monomer: the selected row if there is one, otherwise the table's
 * current row. The structure is the monomer's SMILES from the database, as
 * stored, so any capping groups and atom-map numbers are shown.
 */
class SKETCHER_API MonomerDatabasePopup : public SketcherViewWithWasmOutlineFix
{
    Q_OBJECT
  public:
    /**
     * @param model The model to read the tool state, side bar page and canvas
     * selection from. It must outlive the popup. Pass null for both model
     * and anchor when embedding in a menu.
     * @param anchor The widget that the popup is always shown next to, i.e. the
     * side bar's monomer database button, however the popup is opened
     * @param parent The parent widget, which is also used as the parent of the
     * file chooser and dialogs opened by the load database link
     */
    MonomerDatabasePopup(const SketcherModel* model, QWidget* anchor,
                         QWidget* parent = nullptr);
    ~MonomerDatabasePopup();

    /**
     * Prepare a titleless, compact mutation browser for the menu's widget
     * action.
     */
    void prepareForMenu(const MonomerDatabaseFilter& filter, MonomerType type,
                        QMenu* menu);

    /**
     * Show the popup next to the anchor given at construction. If this is the
     * first opening, or the model's side bar page differs from the page when
     * the popup last closed, the search text is cleared and the filter is
     * reset to the page's default. Otherwise, the search text, filter and sort
     * are kept.
     *
     * Opening the popup never chooses a monomer.
     */
    void showPopup();

    /**
     * Show the popup next to the anchor given at construction, like
     * showPopup(), but with the given filter and an empty search, regardless of
     * the side bar page. This replaces the filter entirely, so it also forgets
     * any values that the previous filter remembered while they were
     * inapplicable. The sort is kept.
     *
     * The side bar page is still recorded when the popup closes, so reopening
     * the popup with showPopup() on the same page keeps this filter.
     *
     * Opening the popup never chooses a monomer.
     */
    void showPopupWithFilter(const MonomerDatabaseFilter& filter);

    /**
     * Select the table row of the model's active monomer, if there is one
     * (see the class documentation). Otherwise clear the table
     * selection, but keep the current index. This never chooses a monomer.
     */
    void syncSelectionToModel();

    /**
     * Set whether the Load Database... or Update Database... link is visible
     */
    void setLoadDatabaseVisible(bool visible);

    /**
     * @return The current filter
     */
    const MonomerDatabaseFilter& getFilter() const;

    /**
     * @return The current sort
     */
    const MonomerDbSort& getSort() const;

    /**
     * @return Whether the popup was opened in mutation mode, i.e. with a canvas
     * selection
     */
    bool isMutationMode() const;

    /**
     * Render the structure of the preview row now, rather than waiting for the
     * deferred update that follows a change of selection, current row or
     * database. This does nothing if the preview is already up to date.
     */
    void updatePreview();

    /**
     * @return The monomer of the row whose structure the preview shows, or
     * nullopt if the preview is empty because there's no preview row. This is
     * set even if the monomer's SMILES couldn't be rendered, in which case the
     * preview is also empty. The preview may be out of date until the deferred
     * update runs (see updatePreview()).
     */
    std::optional<rdkit_extensions::MonomerID> getPreviewMonomer() const;

    /**
     * Resize the popup to fit next to the anchor inside the bounds, and move it
     * there. The table and the structure preview shrink to keep the popup
     * inside the bounds, down to the popup's minimum size. The preview always
     * keeps the structure's aspect ratio. If the normal layout is too wide,
     * switch to compact mode and show the structure in table tooltips. If the
     * minimum size still doesn't fit, keep the top-left corner inside the
     * bounds.
     *
     * The popup calls this when it opens and whenever its screen's available
     * geometry changes.
     *
     * @param anchor_rect The anchor's global geometry
     * @param bounds The area to fit the popup inside, in global coordinates
     */
    void updateGeometryToFit(const QRect& anchor_rect, const QRect& bounds);

  signals:
    /**
     * Emitted when the user chooses a monomer from the table
     */
    void monomerChosen(const rdkit_extensions::MonomerID& monomer);

    /**
     * The menu must close before opening the database file chooser.
     */
    void loadRequested();

  protected:
    /**
     * Overridden QWidget method: record the page at close, however the popup
     * closes
     */
    void hideEvent(QHideEvent* event) override;

  private:
    /**
     * @return Whether the popup can be opened, i.e. it has an anchor and isn't
     * already open
     */
    bool canOpen() const;

    /**
     * Switch between the normal layout and a compact layout that hides the
     * structure preview, moves the filter description above the table, and
     * shows row structures in tooltips. Menus always use compact mode. An
     * anchored popup uses it when the normal layout is too wide.
     * @param compact Whether to use the compact layout
     */
    void setCompact(bool compact);
    void prepareTable();
    void fitMenu(QMenu* menu);
    void watchScreen(QScreen* screen);
    void adaptLayout(int width);
    std::optional<MonomerType> m_target_type;

    /**
     * @return The polymer types in the active canvas selection, or all types
     * when nothing is selected
     */
    MonomerDbPolymerType getAllowedTypes() const;

    /**
     * Clear the search text without updating the table
     */
    void clearSearchText();

    /**
     * Open the popup with the current search text, filter and sort: read the
     * mode, clear the table's current index, refilter, then position and show
     * the popup next to the anchor
     */
    void openPopup();

    /**
     * Re-read the table's monomers from the database, then update the table.
     * This also clears the preview, since a monomer's SMILES may have changed
     * even if its ID didn't.
     */
    void refreshDatabase();

    /**
     * Re-run the filter and sort, then update the table and the widgets that
     * depend on the filter (the filter button, the Type column, and the
     * description)
     */
    void refilter();

    /**
     * Respond to the user changing the filter in the filter popup
     */
    void onFilterChanged(const MonomerDatabaseFilter& filter);

    /**
     * Open the filter popup, initialized from the current filter
     */
    void onFilterButtonClicked();

    /**
     * Apply the search text to the filtered rows and reset the table model,
     * preserving the current row (by monomer ID) when it's still in the table,
     * then synchronize the selection with the model
     */
    void updateTableRows();

    /**
     * Respond to the user clicking a column header
     */
    void onSortRequested(const MonomerDbSort& sort);

    /**
     * Set the header's sort indicator to match the stored sort without
     * requesting another sort
     */
    void updateSortIndicator();

    /**
     * In tool mode, choose the monomer of a row that the user selected
     */
    void onTableSelectionChanged();

    /**
     * In mutation mode, choose the monomer of the clicked row
     */
    void onTableClicked(const QModelIndex& index);

    /**
     * Choose the monomer of the given row
     */
    void chooseRow(int row);

    /**
     * Close the popup if a canvas selection appeared or disappeared
     */
    void onModelSelectionChanged();

    /**
     * Close the popup and ask the user for a monomer database to load
     */
    void onLoadLinkClicked();

    /**
     * Refit the popup next to its anchor after the screen's available geometry
     * changes
     */
    void onAvailableGeometryChanged();

    /**
     * @return The table row of the model's active monomer, if the table
     * should select it (see the class documentation)
     */
    std::optional<int> getModelSelectedRow() const;

    /**
     * @return The row whose structure the preview should show: the selected
     * row if there is one, otherwise the valid current row, or nullopt if
     * there's neither
     */
    std::optional<int> getPreviewRow() const;

    /**
     * Update the preview once control returns to the event loop, which
     * coalesces rapid changes such as keyboard browsing
     */
    void schedulePreviewUpdate();

    /**
     * Clear the preview and forget which monomer it showed, so that the next
     * update renders the preview row again
     */
    void clearPreview();

    /**
     * Tell the table which tooltip would duplicate the structure preview.
     */
    void syncVisiblePreview();

    std::unique_ptr<Ui::MonomerDatabasePopup> m_ui;
    const SketcherModel* m_model;
    MonomerDatabaseTableModel* m_table_model = nullptr;
    MonomerDatabaseFilterPopup* m_filter_popup = nullptr;
    // The table's source list, which is shared with the table model
    std::shared_ptr<const std::vector<rdkit_extensions::MonomerInfo>>
        m_all_monomers;
    // Indices into m_all_monomers that pass the filter, in sorted order
    std::vector<std::size_t> m_filtered_rows;
    MonomerDatabaseFilter m_filter;
    MonomerDbSort m_sort;
    // The side bar page when the popup last closed, or nullopt if it never
    // has
    std::optional<MonomerToolType> m_page_at_close;
    bool m_mutation_mode = false;
    std::optional<MonomerDatabaseFilter> m_drawing_filter;
    MonomerDbPolymerType m_allowed = MonomerDbPolymerType::ALL;
    // Preserve the normal layout's minimum width so the popup can tell when
    // to restore the preview while minimumSizeHint() reflects compact mode.
    int m_normal_min_width = 0;
    // whether the table is being updated programmatically, during which
    // selection changes must not choose a monomer
    bool m_updating_table = false;
    // The monomer whose structure the preview shows, which caches the rendered
    // image until the preview row or the database changes
    std::optional<rdkit_extensions::MonomerID> m_preview_monomer;
    // A single-shot, zero-interval timer for deferred preview updates
    QTimer* m_preview_timer = nullptr;
    // The side bar's monomer database button
    QPointer<QWidget> m_anchor;
    std::vector<QMetaObject::Connection> m_screen_connections;
    boost::signals2::scoped_connection m_database_connection;
};

} // namespace sketcher
} // namespace schrodinger
