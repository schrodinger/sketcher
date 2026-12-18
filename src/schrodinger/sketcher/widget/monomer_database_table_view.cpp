#include "schrodinger/sketcher/widget/monomer_database_table_view.h"

#include <optional>
#include <utility>

#include <QBuffer>
#include <QColor>
#include <QHeaderView>
#include <QHelpEvent>
#include <QKeyEvent>
#include <QPainter>
#include <QPaintEvent>
#include <QProxyStyle>
#include <QStyleOptionViewItem>
#include <QStyledItemDelegate>
#include <QToolTip>

#include "schrodinger/sketcher/sketcher_css_style.h"
#include "schrodinger/sketcher/molviewer/abstract_monomer_item.h"
#include "schrodinger/sketcher/widget/monomer_database_preview.h"
#include "schrodinger/sketcher/widget/monomer_database_table_model.h"
#include "schrodinger/sketcher/widget/widget_utils.h"

namespace schrodinger
{
namespace sketcher
{
namespace
{

static const QString NO_MATCHES_TEXT =
    "No monomers match search & filter criteria";

/**
 * Show structure tooltips and highlight the current row when it isn't
 * selected. Skip Qt's per-cell focus rectangle since the whole row is
 * highlighted.
 */
class MonomerDatabaseItemDelegate : public QStyledItemDelegate
{
  public:
    MonomerDatabaseItemDelegate(MonomerDatabaseTableView* view) :
        QStyledItemDelegate(view),
        m_view(view)
    {
    }

    void paint(QPainter* painter, const QStyleOptionViewItem& option,
               const QModelIndex& index) const override
    {
        if (!(option.state & QStyle::State_Selected) &&
            index.row() == m_view->currentIndex().row()) {
            painter->fillRect(option.rect, QColor(CURRENT_TABLE_ROW_COLOR));
        }
        auto option_without_focus = option;
        option_without_focus.state &= ~QStyle::State_HasFocus;
        QStyledItemDelegate::paint(painter, option_without_focus, index);
    }

    bool helpEvent(QHelpEvent* event, QAbstractItemView* view,
                   const QStyleOptionViewItem& option,
                   const QModelIndex& index) override
    {
        if (event->type() != QEvent::ToolTip) {
            return QStyledItemDelegate::helpEvent(event, view, option, index);
        }
        const auto html = m_view->getStructureToolTip(index);
        if (html.isEmpty()) {
            QToolTip::hideText();
            event->ignore();
        } else {
            QToolTip::showText(event->globalPos(), html, view->viewport(),
                               option.rect);
        }
        return true;
    }

  private:
    MonomerDatabaseTableView* m_view;
};

/**
 * A style that never draws the table's cells as hovered. QTableView passes the
 * hover state of the cell under the cursor to the style both when it paints
 * the cell's row background and through the delegate, and styles such as the
 * Windows style then highlight that one cell, which looks out of place in a
 * table that only highlights whole rows. The view sets that cell from several
 * places (hover events, mouse moves while a button is pressed and scrolling),
 * so the hover state is removed where it's painted instead.
 */
class NoCellHoverStyle : public QProxyStyle
{
  public:
    void drawPrimitive(PrimitiveElement element, const QStyleOption* option,
                       QPainter* painter,
                       const QWidget* widget = nullptr) const override
    {
        auto option_without_hover = get_item_option_without_hover(option);
        if (option_without_hover.has_value() &&
            (element == PE_PanelItemViewRow ||
             element == PE_PanelItemViewItem)) {
            option = &*option_without_hover;
        }
        QProxyStyle::drawPrimitive(element, option, painter, widget);
    }

    void drawControl(ControlElement element, const QStyleOption* option,
                     QPainter* painter,
                     const QWidget* widget = nullptr) const override
    {
        auto option_without_hover = get_item_option_without_hover(option);
        if (option_without_hover.has_value() && element == CE_ItemViewItem) {
            option = &*option_without_hover;
        }
        QProxyStyle::drawControl(element, option, painter, widget);
    }

  private:
    /**
     * @return A copy of the given item view option without the hover state,
     * or nullopt if it isn't an item view option
     */
    static std::optional<QStyleOptionViewItem>
    get_item_option_without_hover(const QStyleOption* option)
    {
        auto* view_option =
            qstyleoption_cast<const QStyleOptionViewItem*>(option);
        if (view_option == nullptr) {
            return std::nullopt;
        }
        auto option_without_hover = *view_option;
        option_without_hover.state &= ~State_MouseOver;
        return option_without_hover;
    }
};

} // namespace

MonomerDatabaseTableView::MonomerDatabaseTableView(QWidget* parent) :
    QTableView(parent)
{
    setItemDelegate(new MonomerDatabaseItemDelegate(this));
    // The table owns its style. (A widget doesn't own the style it's given.)
    auto* style = new NoCellHoverStyle();
    style->setParent(this);
    setStyle(style);
    setSelectionMode(QAbstractItemView::SingleSelection);
    setSelectionBehavior(QAbstractItemView::SelectRows);
    setEditTriggers(QAbstractItemView::NoEditTriggers);
    setWordWrap(false);
    setShowGrid(false);
    setAlternatingRowColors(true);
    setCornerButtonEnabled(false);
    verticalHeader()->hide();
    // Fixed row heights keep model resets fast for large databases, since only
    // the visible rows need to be laid out. Never use ResizeToContents here.
    verticalHeader()->setSectionResizeMode(QHeaderView::Fixed);
    verticalHeader()->setDefaultSectionSize(fontMetrics().height() + 2);
    horizontalHeader()->setHighlightSections(false);
    horizontalHeader()->setSectionsClickable(true);
}

void MonomerDatabaseTableView::setVisiblePreviewMonomer(
    std::optional<rdkit_extensions::MonomerID> monomer)
{
    m_visible_preview_monomer = std::move(monomer);
}

QString
MonomerDatabaseTableView::getStructureToolTip(const QModelIndex& index) const
{
    const auto* table_model =
        qobject_cast<const MonomerDatabaseTableModel*>(index.model());
    if (!index.isValid() || !table_model ||
        m_visible_preview_monomer == table_model->getMonomerID(index.row())) {
        return {};
    }
    const auto& info = table_model->getMonomerInfo(index.row());
    auto picture = get_monomer_preview(info);
    if (picture.isNull()) {
        return {};
    }
    // Match the screen's pixel density and keep the HTML size in logical
    // pixels.
    auto image = render_picture_to_pixmap(picture, MONOMER_PREVIEW_SIZE,
                                          devicePixelRatioF());
    QBuffer buffer;
    buffer.open(QIODevice::WriteOnly);
    image.save(&buffer, "PNG");
    return QString("<p align='center'>"
                   "<img width='%1' height='%2' src='data:image/png;base64,%3'>"
                   "<br>%4</p>")
        .arg(QString::number(MONOMER_PREVIEW_SIZE.width()),
             QString::number(MONOMER_PREVIEW_SIZE.height()),
             QString::fromLatin1(buffer.data().toBase64()),
             get_monomer_db_tool_tip_text(info).toHtmlEscaped());
}

void MonomerDatabaseTableView::setMutationMode(bool mutation_mode)
{
    m_mutation_mode = mutation_mode;
}

bool MonomerDatabaseTableView::isMutationMode() const
{
    return m_mutation_mode;
}

int MonomerDatabaseTableView::calcHeightForRows(int num_rows) const
{
    return horizontalHeader()->sizeHint().height() +
           num_rows * verticalHeader()->defaultSectionSize() + 2 * frameWidth();
}

QSize MonomerDatabaseTableView::sizeHint() const
{
    return {QTableView::sizeHint().width(),
            calcHeightForRows(PREFERRED_VISIBLE_ROWS)};
}

QSize MonomerDatabaseTableView::minimumSizeHint() const
{
    return {QTableView::minimumSizeHint().width(),
            calcHeightForRows(MIN_VISIBLE_ROWS)};
}

QItemSelectionModel::SelectionFlags
MonomerDatabaseTableView::selectionCommand(const QModelIndex& index,
                                           const QEvent* event) const
{
    if (m_mutation_mode) {
        // Stop the selection at its source, so that the user only ever moves
        // the current index
        return QItemSelectionModel::NoUpdate;
    }
    return QTableView::selectionCommand(index, event);
}

void MonomerDatabaseTableView::keyPressEvent(QKeyEvent* event)
{
    const auto key = event->key();
    if (key == Qt::Key_Return || key == Qt::Key_Enter || key == Qt::Key_Space) {
        // Consume these keys so that Qt doesn't also change the selection or
        // emit activated()
        event->accept();
        if (!event->isAutoRepeat() && currentIndex().isValid()) {
            emit commitRequested(currentIndex().row());
        }
        return;
    }
    QTableView::keyPressEvent(event);
}

void MonomerDatabaseTableView::updateRow(int row)
{
    if (row >= 0) {
        viewport()->update(QRect(0, rowViewportPosition(row),
                                 viewport()->width(), rowHeight(row)));
    }
}

void MonomerDatabaseTableView::currentChanged(const QModelIndex& current,
                                              const QModelIndex& previous)
{
    QTableView::currentChanged(current, previous);
    // The current row highlight spans the whole row, but Qt only repaints the
    // current and previous cells
    updateRow(previous.row());
    updateRow(current.row());
}

void MonomerDatabaseTableView::paintEvent(QPaintEvent* event)
{
    QTableView::paintEvent(event);
    if (model() == nullptr || model()->rowCount() > 0) {
        return;
    }
    QPainter painter(viewport());
    auto font = painter.font();
    font.setItalic(true);
    painter.setFont(font);
    painter.setPen(QColor(INFO_TEXT_COLOR));
    painter.drawText(viewport()->rect(), Qt::AlignCenter | Qt::TextWordWrap,
                     NO_MATCHES_TEXT);
}

} // namespace sketcher
} // namespace schrodinger

#include "schrodinger/sketcher/widget/monomer_database_table_view.moc"
