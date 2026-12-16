#include "schrodinger/sketcher/widget/monomer_database_popup.h"

#include <algorithm>
#include <utility>

#include <QHeaderView>
#include <QHideEvent>
#include <QIcon>
#include <QItemSelectionModel>
#include <QLineEdit>
#include <QMenu>
#include <QMetaObject>
#include <QPicture>
#include <QScreen>
#include <QSignalBlocker>
#include <QStyle>
#include <QTimer>

#include "schrodinger/rdkit_extensions/monomer_mol.h" // ChainType
#include "schrodinger/sketcher/dialog/custom_title_bar.h"
#include "schrodinger/sketcher/dialog/file_import_export.h"
#include "schrodinger/sketcher/model/sketcher_model.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"
#include "schrodinger/sketcher/sketcher_css_style.h"
#include "schrodinger/sketcher/ui/ui_monomer_database_popup.h"
#include "schrodinger/sketcher/widget/monomer_database_filter_popup.h"
#include "schrodinger/sketcher/widget/monomer_database_preview.h"
#include "schrodinger/sketcher/widget/monomer_database_table_model.h"
#include "schrodinger/sketcher/widget/scaled_picture_label.h"
#include "schrodinger/sketcher/widget/widget_utils.h"

using schrodinger::rdkit_extensions::MonomerDatabase;
using schrodinger::rdkit_extensions::MonomerInfo;

namespace schrodinger
{
namespace sketcher
{

static const QString SEARCH_ICON_PATH = ":icons/search.svg";
static const QString LOAD_DATABASE_TEXT = "Load Database...";
static const QString UPDATE_DATABASE_TEXT = "Update Database...";

/**
 * @return The filter to use when the popup opens on the given page
 */
static MonomerDatabaseFilter get_page_default_filter(MonomerToolType page)
{
    return MonomerDatabaseFilter((page == MonomerToolType::AMINO_ACID
                                      ? MonomerDbPolymerType::PEPTIDE
                                      : MonomerDbPolymerType::NUCLEIC_ACID) |
                                 MonomerDbPolymerType::CHEM);
}

/**
 * @return The text for the match count label
 */
static QString get_match_count_text(int num_matches)
{
    return QString("%1 %2")
        .arg(num_matches)
        .arg(num_matches == 1 ? "match" : "matches");
}

MonomerDatabasePopup::MonomerDatabasePopup(const SketcherModel* model,
                                           QWidget* anchor, QWidget* parent) :
    SketcherViewWithWasmOutlineFix(parent),
    m_model(model),
    m_anchor(anchor)
{
    setObjectName("monomer_db_popup");
    m_ui.reset(new Ui::MonomerDatabasePopup());
    m_ui->setupUi(this);
    if (model) {
        setWindowFlags(Qt::Popup);
    }
    setStyleSheet(MONOMER_DATABASE_POPUP_STYLE);
    // A popup never has a native title bar
    auto* title_bar =
        new CustomTitleBar(windowTitle(), this, TitleBarType::POPUP);
    title_bar->setObjectName("monomer_db_title_bar");
    title_bar->m_title_label->setObjectName("monomer_db_title_lbl");
    auto* close_button = title_bar->getCloseButton();
    close_button->setObjectName("monomer_db_close_btn");
    m_ui->main_layout->insertWidget(0, title_bar);
    title_bar->setHidden(!model);
    m_ui->monomer_db_load_link->setStyleSheet(TEXT_LINK_STYLE);
    m_ui->monomer_db_close_link->setStyleSheet(TEXT_LINK_STYLE);
    m_ui->monomer_db_search_le->addAction(QIcon(SEARCH_ICON_PATH),
                                          QLineEdit::LeadingPosition);

    m_table_model = new MonomerDatabaseTableModel(this);
    auto* table = m_ui->monomer_db_table;
    table->setModel(m_table_model);
    auto* header = table->horizontalHeader();
    header->setSectionResizeMode(QHeaderView::Interactive);
    header->setSectionResizeMode(static_cast<int>(MonomerDbColumn::NAME),
                                 QHeaderView::Stretch);
    table->setColumnWidth(static_cast<int>(MonomerDbColumn::SYMBOL), 90);
    table->setColumnWidth(static_cast<int>(MonomerDbColumn::POLYMER_TYPE), 85);
    table->setColumnWidth(static_cast<int>(MonomerDbColumn::NATURAL_ANALOG),
                          55);
    // Enabling sorting immediately sorts by the header's sort indicator, so
    // set the indicator to the stored sort first
    updateSortIndicator();
    table->setSortingEnabled(true);

    connect(m_table_model, &MonomerDatabaseTableModel::sortRequested, this,
            &MonomerDatabasePopup::onSortRequested);
    connect(table->selectionModel(), &QItemSelectionModel::selectionChanged,
            this, &MonomerDatabasePopup::onTableSelectionChanged);
    connect(table, &MonomerDatabaseTableView::clicked, this,
            &MonomerDatabasePopup::onTableClicked);
    connect(table, &MonomerDatabaseTableView::commitRequested, this,
            &MonomerDatabasePopup::chooseRow);

    m_ui->monomer_db_image_lbl->setSizeHint(MONOMER_PREVIEW_SIZE);
    m_preview_timer = new QTimer(this);
    m_preview_timer->setSingleShot(true);
    m_preview_timer->setInterval(0);
    connect(m_preview_timer, &QTimer::timeout, this,
            &MonomerDatabasePopup::updatePreview);
    // Programmatic changes with blocked signals and model resets update the
    // preview explicitly
    connect(table->selectionModel(), &QItemSelectionModel::selectionChanged,
            this, &MonomerDatabasePopup::schedulePreviewUpdate);
    connect(table->selectionModel(), &QItemSelectionModel::currentChanged, this,
            &MonomerDatabasePopup::schedulePreviewUpdate);
    connect(m_ui->monomer_db_search_le, &QLineEdit::textChanged, this,
            &MonomerDatabasePopup::updateTableRows);
    connect(close_button, &QToolButton::clicked, this,
            &MonomerDatabasePopup::hide);
    connect(m_ui->monomer_db_close_link, &QToolButton::clicked, this,
            [this]() { window()->close(); });
    connect(m_ui->monomer_db_load_link, &QToolButton::clicked, this,
            &MonomerDatabasePopup::onLoadLinkClicked);
    if (model) {
        connect(m_model, &SketcherModel::selectionChanged, this,
                &MonomerDatabasePopup::onModelSelectionChanged);
        m_filter = get_page_default_filter(model->getMonomerToolType());
    }

    auto* filter_button = m_ui->monomer_db_filter_btn;
    m_filter_popup = new MonomerDatabaseFilterPopup(filter_button, this);
    configure_button_popup(filter_button, m_filter_popup);
    // A click outside the filter popup, including on the filter button, only
    // dismisses it and doesn't fire this signal/slot
    connect(filter_button, &QToolButton::clicked, this,
            &MonomerDatabasePopup::onFilterButtonClicked);
    connect(m_filter_popup, &MonomerDatabaseFilterPopup::filterChanged, this,
            &MonomerDatabasePopup::onFilterChanged);

    // Read the database directly rather than relying on any other database
    // listener (such as SketcherModel) having run first
    m_database_connection =
        MonomerDatabase::instance().subscribeToChanges([this]() {
            QMetaObject::invokeMethod(
                this, [this]() { refreshDatabase(); }, Qt::AutoConnection);
        });
    refreshDatabase();
}

MonomerDatabasePopup::~MonomerDatabasePopup() = default;

void MonomerDatabasePopup::refreshDatabase()
{
    const auto& db = MonomerDatabase::instance();
    auto custom_monomers = db.getCustomMonomers();
    const bool has_custom_monomers = !custom_monomers.empty();
    m_all_monomers = std::make_shared<const std::vector<MonomerInfo>>(
        get_monomer_database_table_monomers(std::move(custom_monomers),
                                            db.getCoreMonomers()));
    m_ui->monomer_db_load_link->setText(
        has_custom_monomers ? UPDATE_DATABASE_TEXT : LOAD_DATABASE_TEXT);
    // The preview row's monomer may keep its ID but have a different SMILES,
    // so never keep showing the old structure. Refiltering schedules an update
    // that renders the preview row from the new cache.
    clearPreview();
    refilter();
}

void MonomerDatabasePopup::refilter()
{
    m_filtered_rows =
        filter_and_sort_monomers(*m_all_monomers, m_filter, m_sort);
    // The polymer filter alone cannot distinguish bases, sugars and
    // phosphates when the user edits or clears the natural analog filter.
    if (m_target_type && *m_target_type != MonomerType::PEPTIDE) {
        std::erase_if(m_filtered_rows, [this](auto row) {
            return !matches_mutation_type(m_all_monomers->at(row),
                                          *m_target_type);
        });
    }
    // The Type column is only useful when more than one polymer type is shown
    m_ui->monomer_db_table->setColumnHidden(
        static_cast<int>(MonomerDbColumn::POLYMER_TYPE),
        count_flags(m_filter.getPolymerTypes()) == 1);
    m_ui->monomer_db_filter_btn->setStyleSheet(
        m_filter.isFiltering() ? MONOMER_DATABASE_FILTER_BUTTON_FILTERING_STYLE
                               : MONOMER_DATABASE_FILTER_BUTTON_STYLE);
    m_ui->monomer_db_description_lbl->setText(
        QString::fromStdString(m_filter.getDescription()));
    updateTableRows();
}

void MonomerDatabasePopup::onFilterChanged(const MonomerDatabaseFilter& filter)
{
    m_filter = filter;
    refilter();
}

void MonomerDatabasePopup::onFilterButtonClicked()
{
    m_filter_popup->showPopup(m_filter, m_allowed);
}

void MonomerDatabasePopup::updateTableRows()
{
    auto* table = m_ui->monomer_db_table;
    auto* selection_model = table->selectionModel();
    // Remember the current row by ID, since its row number may change
    std::optional<rdkit_extensions::MonomerID> current_id;
    if (auto current = table->currentIndex(); current.isValid()) {
        current_id = m_table_model->getMonomerID(current.row());
    }
    m_updating_table = true;
    auto rows =
        filter_by_search_text(*m_all_monomers, m_filtered_rows,
                              m_ui->monomer_db_search_le->text().toStdString());
    m_table_model->setMonomers(m_all_monomers, std::move(rows));
    if (current_id.has_value()) {
        if (auto row = m_table_model->getRow(*current_id)) {
            // Restore the browsing row. If the monomer disappeared or was
            // filtered out, the current index stays cleared rather than moving
            // to another monomer.
            QSignalBlocker blocker(selection_model);
            selection_model->setCurrentIndex(m_table_model->index(*row, 0),
                                             QItemSelectionModel::NoUpdate);
        }
    }
    m_updating_table = false;
    m_ui->monomer_db_match_count_lbl->setText(
        get_match_count_text(m_table_model->rowCount()));
    // A row selected by the model takes precedence over the browsing row
    syncSelectionToModel();
}

/**
 * @return The monomer that the model's active draw tool draws on the current
 * side bar page: the page's database monomer, or the standard monomer button's
 * monomer (e.g. dA when the A button shows dA). Returns nullopt for any other
 * draw tool, including the full nucleotide tools.
 */
static std::optional<rdkit_extensions::MonomerID>
get_active_monomer(const SketcherModel& model)
{
    switch (model.getDrawTool()) {
        case DrawTool::MONOMER_DB_MONOMER:
            return model.getMonomerDbMonomer();
        case DrawTool::MONOMER:
            break;
        default:
            return std::nullopt;
    }
    if (model.getMonomerToolType() == MonomerToolType::AMINO_ACID) {
        return rdkit_extensions::MonomerID{
            model.getValueString(ModelKey::AMINO_ACID_SYMBOL).toStdString(),
            rdkit_extensions::ChainType::PEPTIDE};
    }
    if (!NUCLEIC_ACID_TOOL_TO_RES_NAME.contains(model.getNucleicAcidTool())) {
        return std::nullopt;
    }
    return rdkit_extensions::MonomerID{
        model.getValue(ModelKey::NUCLEIC_ACID_SYMBOL)
            .value<NucleicAcidMutation>()
            .symbol.toStdString(),
        rdkit_extensions::ChainType::RNA};
}

std::optional<int> MonomerDatabasePopup::getModelSelectedRow() const
{
    if (!m_model || m_model->hasActiveSelection()) {
        return std::nullopt;
    }
    auto monomer = get_active_monomer(*m_model);
    if (!monomer.has_value()) {
        return std::nullopt;
    }
    // A monomer that isn't in the table (e.g. a native monomer such as A, or a
    // database monomer that's no longer in the table because the database
    // changed and the model hasn't been updated yet) selects nothing
    return m_table_model->getRow(*monomer);
}

void MonomerDatabasePopup::syncSelectionToModel()
{
    auto* table = m_ui->monomer_db_table;
    auto* selection_model = table->selectionModel();
    {
        // Block the signals so that synchronizing never chooses a monomer
        QSignalBlocker blocker(selection_model);
        if (auto row = getModelSelectedRow()) {
            auto index = m_table_model->index(*row, 0);
            selection_model->setCurrentIndex(
                index, QItemSelectionModel::ClearAndSelect |
                           QItemSelectionModel::Rows);
            table->scrollTo(index);
        } else {
            // Unlike clear(), this keeps the current index
            selection_model->clearSelection();
        }
    }
    // The view and the preview didn't see the blocked signals, so update them
    // explicitly
    table->viewport()->update();
    schedulePreviewUpdate();
}

std::optional<int> MonomerDatabasePopup::getPreviewRow() const
{
    auto* table = m_ui->monomer_db_table;
    const auto selected = table->selectionModel()->selectedRows();
    if (selected.size() == 1) {
        return selected.front().row();
    }
    if (auto current = table->currentIndex();
        current.isValid() && current.row() >= 0 &&
        current.row() < m_table_model->rowCount()) {
        return current.row();
    }
    return std::nullopt;
}

void MonomerDatabasePopup::schedulePreviewUpdate()
{
    // Restarting a pending timer coalesces the updates
    m_preview_timer->start();
}

void MonomerDatabasePopup::syncVisiblePreview()
{
    m_ui->monomer_db_table->setVisiblePreviewMonomer(
        m_ui->monomer_db_image_frame->isHidden() ? std::nullopt
                                                 : m_preview_monomer);
}

void MonomerDatabasePopup::clearPreview()
{
    m_preview_monomer.reset();
    m_ui->monomer_db_image_lbl->clearPicture();
    syncVisiblePreview();
}

void MonomerDatabasePopup::updatePreview()
{
    m_preview_timer->stop();
    // Resolve the preview row now, rather than when the update was scheduled,
    // so that this always uses the latest table contents
    const auto row = getPreviewRow();
    if (!row.has_value()) {
        clearPreview();
        return;
    }
    auto monomer = m_table_model->getMonomerID(*row);
    if (m_preview_monomer == monomer) {
        // the image is cached
        return;
    }
    m_preview_monomer = std::move(monomer);
    m_ui->monomer_db_image_lbl->setPicture(
        get_monomer_preview(m_table_model->getMonomerInfo(*row)));
    syncVisiblePreview();
}

std::optional<rdkit_extensions::MonomerID>
MonomerDatabasePopup::getPreviewMonomer() const
{
    return m_preview_monomer;
}

bool MonomerDatabasePopup::canOpen() const
{
    // Opening the popup while it's visible shouldn't currently happen, since
    // the popup is hidden by the time anything tries to reopen it, but we make
    // it a no-op to be safe. Otherwise, we'd duplicate the screen connections
    // and reset the table while the user is using it.
    return m_anchor && !isVisible();
}

void MonomerDatabasePopup::clearSearchText()
{
    // The table is updated when the popup opens
    QSignalBlocker blocker(m_ui->monomer_db_search_le);
    m_ui->monomer_db_search_le->clear();
}

void MonomerDatabasePopup::showPopup()
{
    if (!canOpen()) {
        return;
    }
    const auto page = m_model->getMonomerToolType();
    if (!m_page_at_close.has_value() || *m_page_at_close != page) {
        clearSearchText();
        m_filter = get_page_default_filter(page);
    }
    openPopup();
}

void MonomerDatabasePopup::showPopupWithFilter(
    const MonomerDatabaseFilter& filter)
{
    if (!canOpen()) {
        return;
    }
    // This skips the page reset rule, which would otherwise overwrite the
    // requested filter
    clearSearchText();
    m_filter = filter;
    openPopup();
}

MonomerDbPolymerType MonomerDatabasePopup::getAllowedTypes() const
{
    using Type = MonomerDbPolymerType;
    if (!m_model->hasActiveSelection()) {
        return Type::ALL;
    }
    auto allowed = Type::NONE;
    if (m_model->hasPeptideSelection()) {
        allowed = allowed | Type::PEPTIDE;
    }
    if (m_model->hasChemSelection()) {
        allowed = allowed | Type::CHEM;
    }
    if (m_model->hasNucleicAcidSelection()) {
        allowed = allowed | Type::NUCLEIC_ACID;
    }
    return allowed;
}

bool matches_mutation_type(const MonomerInfo& info, MonomerType type)
{
    const auto id = get_monomer_id(info);
    return id && get_monomer_type(id->symbol, id->chain_type) == type;
}

void MonomerDatabasePopup::prepareTable()
{
    m_ui->monomer_db_table->setMutationMode(m_mutation_mode);
    // A reused browser must not keep the previous menu's browsing row.
    m_ui->monomer_db_table->selectionModel()->clearCurrentIndex();
    refilter();
    updatePreview();
}

void MonomerDatabasePopup::watchScreen(QScreen* screen)
{
    for (auto signal :
         {&QScreen::availableGeometryChanged, &QScreen::geometryChanged}) {
        m_screen_connections.push_back(
            connect(screen, signal, this,
                    &MonomerDatabasePopup::onAvailableGeometryChanged));
    }
}

void MonomerDatabasePopup::prepareForMenu(const MonomerDatabaseFilter& filter,
                                          MonomerType type, QMenu* menu)
{
    m_target_type = type;
    m_mutation_mode = true;
    m_allowed = filter.getPolymerTypes();
    m_filter = filter;
    clearSearchText();
    prepareTable();
    fitMenu(menu);
    watchScreen(menu->screen());
    setFocusProxy(m_ui->monomer_db_search_le);
}

void MonomerDatabasePopup::fitMenu(QMenu* menu)
{
    // Let Qt position the submenu on either side or over its ancestors.
    // Reserve the menu frame and desktop margins before sizing its content.
    const auto bounds = get_popup_bounds(menu);
    const auto metric = [menu](QStyle::PixelMetric name) {
        return menu->style()->pixelMetric(name, nullptr, menu);
    };
    const int frame = metric(QStyle::PM_MenuPanelWidth) +
                      metric(QStyle::PM_MenuDesktopFrameWidth);
    const auto available =
        bounds.size() - 2 * QSize(frame + metric(QStyle::PM_MenuHMargin),
                                  frame + metric(QStyle::PM_MenuVMargin));
    ensurePolished();
    setCompact(true);
    layout()->activate();
    setFixedSize(sizeHint().boundedTo(available).expandedTo(minimumSizeHint()));
    if (menu->isVisible()) {
        menu->adjustSize();
        menu->move(
            std::max(bounds.left(),
                     std::min(menu->x(), bounds.right() + 1 - menu->width())),
            std::max(bounds.top(), std::min(menu->y(), bounds.bottom() + 1 -
                                                           menu->height())));
    }
}

void MonomerDatabasePopup::openPopup()
{
    m_mutation_mode = m_model->hasActiveSelection();
    m_allowed = getAllowedTypes();
    if (m_mutation_mode) {
        m_drawing_filter = m_filter;
        const auto types = m_filter.getPolymerTypes() & m_allowed;
        m_filter.setPolymerTypes(types == MonomerDbPolymerType::NONE ? m_allowed
                                                                     : types);
    }
    prepareTable();
    watchScreen(m_anchor->screen());
    updateGeometryToFit(get_global_geometry(m_anchor),
                        get_popup_bounds(m_anchor));
    // Showing a popup gives the focus to the widget in it that last had the
    // focus. Make that the search box before showing, since a table that gets
    // the focus without a current index makes its first row current.
    m_ui->monomer_db_search_le->setFocus(Qt::PopupFocusReason);
    show_popup_next_to_widget(this, m_anchor);
}

void MonomerDatabasePopup::setCompact(bool compact)
{
    auto* frame = m_ui->monomer_db_image_frame;
    if (frame->isHidden() == compact) {
        return;
    }
    frame->setHidden(compact);
    syncVisiblePreview();
    auto* description = m_ui->monomer_db_description_lbl;
    auto* grid = m_ui->body_layout;
    grid->removeWidget(description);
    grid->addWidget(description, compact ? 1 : 0, compact ? 0 : 1);
    description->setAlignment(Qt::AlignVCenter |
                              (compact ? Qt::AlignRight : Qt::AlignLeft));
}

void MonomerDatabasePopup::adaptLayout(int width)
{
    ensurePolished();
    layout()->activate();
    if (m_normal_min_width == 0) {
        m_normal_min_width = minimumSizeHint().width();
    }
    setCompact(width < m_normal_min_width);
    layout()->activate();
}

void MonomerDatabasePopup::updateGeometryToFit(const QRect& anchor_rect,
                                               const QRect& bounds)
{
    adaptLayout(bounds.width());
    const auto full_size = sizeHint();
    const auto minimum_size = minimumSizeHint();
    // Shrink the popup (and so the table, which is the only part that can
    // shrink) to fit above or below the anchor, but no smaller than the
    // minimum layout
    const int height =
        std::max(std::min(full_size.height(),
                          calc_max_popup_height(anchor_rect, bounds)),
                 minimum_size.height());
    const int width = std::max(std::min(full_size.width(), bounds.width()),
                               minimum_size.width());
    resize(width, height);
    move(calc_popup_position(size(), anchor_rect, bounds));
}

void MonomerDatabasePopup::onAvailableGeometryChanged()
{
    if (isVisible() && m_target_type) {
        fitMenu(qobject_cast<QMenu*>(parentWidget()));
        m_filter_popup->reposition();
    } else if (isVisible() && m_anchor) {
        updateGeometryToFit(get_global_geometry(m_anchor),
                            get_popup_bounds(m_anchor));
        // Moving this popup may have moved the filter button
        m_filter_popup->reposition();
    }
}

void MonomerDatabasePopup::hideEvent(QHideEvent* event)
{
    SketcherViewWithWasmOutlineFix::hideEvent(event);
    // The filter popup is a separate window, so it doesn't hide with this one
    m_filter_popup->hide();
    if (m_model) {
        m_page_at_close = m_model->getMonomerToolType();
    }
    if (m_drawing_filter) {
        m_filter = *m_drawing_filter;
        m_drawing_filter.reset();
    }
    for (const auto& connection : m_screen_connections) {
        disconnect(connection);
    }
    m_screen_connections.clear();
}

void MonomerDatabasePopup::onSortRequested(const MonomerDbSort& sort)
{
    if (sort == m_sort) {
        return;
    }
    m_sort = sort;
    updateSortIndicator();
    refilter();
}

void MonomerDatabasePopup::updateSortIndicator()
{
    auto* header = m_ui->monomer_db_table->horizontalHeader();
    QSignalBlocker blocker(header);
    header->setSortIndicator(static_cast<int>(m_sort.column),
                             m_sort.ascending ? Qt::AscendingOrder
                                              : Qt::DescendingOrder);
}

void MonomerDatabasePopup::onTableSelectionChanged()
{
    if (m_updating_table || m_mutation_mode) {
        return;
    }
    const auto selected =
        m_ui->monomer_db_table->selectionModel()->selectedRows();
    if (selected.size() == 1) {
        chooseRow(selected.front().row());
    }
}

void MonomerDatabasePopup::onTableClicked(const QModelIndex& index)
{
    if (m_mutation_mode && index.isValid()) {
        chooseRow(index.row());
    }
}

void MonomerDatabasePopup::chooseRow(int row)
{
    if (row < 0 || row >= m_table_model->rowCount()) {
        return;
    }
    emit monomerChosen(m_table_model->getMonomerID(row));
}

void MonomerDatabasePopup::onModelSelectionChanged()
{
    // The mode is fixed while the popup is open. The scene may re-emit
    // selectionChanged without the selection changing (e.g. while rebuilding
    // items after a mutation), so only close if the mode would change.
    if (isVisible() && (m_model->hasActiveSelection() != m_mutation_mode ||
                        getAllowedTypes() != m_allowed)) {
        hide();
    }
}

void MonomerDatabasePopup::onLoadLinkClicked()
{
    // Close the popup before the file chooser opens. It stays closed
    // afterwards, however the load turns out. The chooser and result dialogs
    // are parented to the popup's parent, since the popup is hidden.
    if (m_target_type) {
        emit loadRequested();
        return;
    }
    hide();
    load_monomer_database_from_file(parentWidget());
}

void MonomerDatabasePopup::setLoadDatabaseVisible(bool visible)
{
    m_ui->monomer_db_load_link->setVisible(visible);
}

const MonomerDatabaseFilter& MonomerDatabasePopup::getFilter() const
{
    return m_filter;
}

const MonomerDbSort& MonomerDatabasePopup::getSort() const
{
    return m_sort;
}

bool MonomerDatabasePopup::isMutationMode() const
{
    return m_mutation_mode;
}

} // namespace sketcher
} // namespace schrodinger

#include "schrodinger/sketcher/widget/monomer_database_popup.moc"
