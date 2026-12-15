#include "schrodinger/sketcher/widget/monomer_symbol_popup.h"

#include <algorithm>

#include <QApplication>
#include <QButtonGroup>
#include <QFont>
#include <QGridLayout>
#include <QIcon>
#include <QPainter>
#include <QPixmap>
#include <QToolButton>

#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/sketcher/model/sketcher_model.h"
#include "schrodinger/sketcher/rdkit/monomer_analog.h"
#include "schrodinger/sketcher/sketcher_css_style.h"

namespace schrodinger
{
namespace sketcher
{

static const QString MONOMER_DB_ICON_PATH = ":icons/monomer_db.svg";
static const QColor MONOMER_DB_ICON_TEXT_COLOR{"#333333"};
static constexpr int NUM_COLUMNS = 4;
static constexpr QSize BUTTON_MIN_SIZE{32, 30};
static constexpr QSize BUTTON_MAX_SIZE{32, 32};
static constexpr QSize MONOMER_DB_ICON_SIZE{28, 26};
/// The size of the folder in the Monomer Database entry's icon
static constexpr int MONOMER_DB_FOLDER_SIZE = 23;
/// The pixel size of the symbol drawn in the Monomer Database entry's icon
static constexpr int MONOMER_DB_ICON_FONT_PIXEL_SIZE = 10;

namespace
{

/**
 * The settings that depend on the side bar page that a popup's button is on
 */
struct PageSettings {
    /// The chain type of the popup's monomers
    rdkit_extensions::ChainType chain_type;
    /// The polymer type to filter the Monomer Database popup by
    MonomerDbPolymerType polymer_type;
    /// The prefix for the monomer buttons' object names, which are
    /// "<prefix>_<symbol>_btn"
    std::string object_name_prefix;
};

} // namespace

/**
 * @return The settings for a popup whose button is on the given page
 */
static const PageSettings& get_page_settings(MonomerToolType page)
{
    static const PageSettings AMINO_ACID_SETTINGS{
        rdkit_extensions::ChainType::PEPTIDE, MonomerDbPolymerType::PEPTIDE,
        "analog"};
    static const PageSettings NUCLEIC_ACID_SETTINGS{
        rdkit_extensions::ChainType::RNA, MonomerDbPolymerType::NUCLEIC_ACID,
        "na_analog"};
    return page == MonomerToolType::AMINO_ACID ? AMINO_ACID_SETTINGS
                                               : NUCLEIC_ACID_SETTINGS;
}

/**
 * @return The icon for the Monomer Database entry: the Monomer Database
 * (folder) icon, with the given symbol drawn small in the upper-right corner
 */
static QIcon get_monomer_db_icon(const QString& symbol)
{
    const auto dpr = qApp->devicePixelRatio();
    QPixmap pixmap(MONOMER_DB_ICON_SIZE * dpr);
    pixmap.setDevicePixelRatio(dpr);
    pixmap.fill(Qt::transparent);
    QPainter painter(&pixmap);
    painter.setRenderHint(QPainter::Antialiasing);
    painter.setRenderHint(QPainter::TextAntialiasing);
    const QRect folder_rect(
        0, MONOMER_DB_ICON_SIZE.height() - MONOMER_DB_FOLDER_SIZE,
        MONOMER_DB_FOLDER_SIZE, MONOMER_DB_FOLDER_SIZE);
    QIcon(MONOMER_DB_ICON_PATH).paint(&painter, folder_rect);
    QFont font = QFont(FONT_LIST);
    font.setPixelSize(MONOMER_DB_ICON_FONT_PIXEL_SIZE);
    font.setBold(true);
    painter.setFont(font);
    painter.setPen(MONOMER_DB_ICON_TEXT_COLOR);
    painter.drawText(QRect(QPoint(0, 0), MONOMER_DB_ICON_SIZE),
                     Qt::AlignTop | Qt::AlignRight, symbol);
    return QIcon(pixmap);
}

MonomerSymbolPopup::MonomerSymbolPopup(
    MonomerToolType page, const std::string& standard_symbol,
    const std::vector<std::string>& analog_symbols, QWidget* parent) :
    ModularPopup(parent),
    m_page(page),
    m_natural_analog(get_natural_analog_for_button(
        standard_symbol, get_page_settings(page).chain_type))
{
    const auto& settings = get_page_settings(page);
    auto* layout = new QGridLayout(this);
    layout->setContentsMargins(2, 2, 2, 2);
    layout->setSpacing(0);
    auto* group = new QButtonGroup(this);

    std::vector<std::string> symbols = {standard_symbol};
    symbols.insert(symbols.end(), analog_symbols.begin(), analog_symbols.end());
    for (int id = 0; id < static_cast<int>(symbols.size()); ++id) {
        const auto& symbol = symbols[id];
        auto* button = new QToolButton(this);
        button->setText(QString::fromStdString(symbol));
        button->setCheckable(true);
        button->setMinimumSize(BUTTON_MIN_SIZE);
        button->setMaximumSize(BUTTON_MAX_SIZE);
        button->setObjectName(QString::fromStdString(
            settings.object_name_prefix + "_" + symbol + "_btn"));
        button->setStyleSheet(get_atom_element_or_monomer_style(symbol.size()));
        layout->addWidget(button, id / NUM_COLUMNS, id % NUM_COLUMNS);
        group->addButton(button);
        m_id_to_monomer[id] = {symbol, settings.chain_type};
    }

    // The Monomer Database entry goes in its own row after the monomers. It
    // isn't in the button group, since it isn't a selectable monomer.
    m_monomer_db_button = new QToolButton(this);
    m_monomer_db_button->setObjectName("analog_monomer_db_btn");
    m_monomer_db_button->setMinimumSize(BUTTON_MIN_SIZE);
    m_monomer_db_button->setMaximumSize(BUTTON_MAX_SIZE);
    m_monomer_db_button->setIconSize(MONOMER_DB_ICON_SIZE);
    m_monomer_db_button->setIcon(
        get_monomer_db_icon(QString::fromStdString(standard_symbol)));
    // the popup's page makes the polymer type clear, so the tooltip doesn't
    // mention it
    m_monomer_db_button->setToolTip(
        QString("Monomer database: %1")
            .arg(QString::fromStdString(
                getMonomerDatabaseFilter().getDescription(
                    /* include_polymer_types = */ false))));
    const int monomer_db_row =
        (static_cast<int>(symbols.size()) + NUM_COLUMNS - 1) / NUM_COLUMNS;
    layout->addWidget(m_monomer_db_button, monomer_db_row, 0);
    // The entry is only shown once updateFromDatabase() finds that it would
    // open a non-empty table
    m_monomer_db_button->hide();
    connect(m_monomer_db_button, &QToolButton::clicked, this,
            &MonomerSymbolPopup::onMonomerDatabaseButtonClicked);

    setStyleSheet(ATOM_ELEMENT_OR_MONOMER_STYLE);
    setButtonGroup(group);
    // The monomers' tooltips are set by updateFromDatabase()
}

QString MonomerSymbolPopup::getSymbolForId(int id) const
{
    auto it = m_id_to_monomer.find(id);
    if (it == m_id_to_monomer.end()) {
        return {};
    }
    return QString::fromStdString(it->second.symbol);
}

std::optional<int> MonomerSymbolPopup::getIdForMonomer(
    const rdkit_extensions::MonomerID& monomer) const
{
    for (const auto& [id, popup_monomer] : m_id_to_monomer) {
        if (popup_monomer == monomer) {
            return id;
        }
    }
    return std::nullopt;
}

void MonomerSymbolPopup::updateFromDatabase(
    const SymbolsByNaturalAnalog& table_symbols)
{
    updateToolTips();
    // This is equivalent to checking whether getMonomerDatabaseFilter()
    // matches any of the table's monomers that aren't in this popup
    const auto& settings = get_page_settings(m_page);
    auto symbols_it =
        table_symbols.find({settings.polymer_type, m_natural_analog});
    const bool show_monomer_db_button =
        symbols_it != table_symbols.end() &&
        std::ranges::any_of(symbols_it->second, [this, &settings](
                                                    const auto& symbol) {
            return !getIdForMonomer({symbol, settings.chain_type}).has_value();
        });
    if (show_monomer_db_button == m_monomer_db_button->isHidden()) {
        m_monomer_db_button->setHidden(!show_monomer_db_button);
        if (isVisible()) {
            // Fit the popup to its new contents. As in
            // show_popup_next_to_widget(), don't mark it as explicitly resized,
            // so that it's sized to fit the next time it's shown.
            adjustSize();
            setAttribute(Qt::WA_Resized, false);
        }
    }
}

MonomerDatabaseFilter MonomerSymbolPopup::getMonomerDatabaseFilter() const
{
    return make_natural_analog_filter(get_page_settings(m_page).polymer_type,
                                      NaturalAnalogFilter::SPECIFIC,
                                      m_natural_analog);
}

bool MonomerSymbolPopup::isEmpty() const
{
    return m_id_to_monomer.size() <= 1 && m_monomer_db_button->isHidden();
}

void MonomerSymbolPopup::updateToolTips()
{
    const auto& db = rdkit_extensions::MonomerDatabase::instance();
    for (const auto& [id, monomer] : m_id_to_monomer) {
        // getMonomerInfo prefers a custom monomer over a core monomer with the
        // same symbol and chain type, which matches what would get drawn in the
        // scene
        auto info = db.getMonomerInfo(monomer.symbol, monomer.chain_type);
        auto name = info.name.value_or("");
        if (auto* button = m_group->button(id)) {
            button->setToolTip(
                QString::fromStdString(name.empty() ? monomer.symbol : name));
        }
    }
}

void MonomerSymbolPopup::onMonomerDatabaseButtonClicked()
{
    close();
    emit monomerDatabaseRequested(getMonomerDatabaseFilter());
}

void MonomerSymbolPopup::generateButtonPackets()
{
    auto buttons = m_group->buttons();
    for (int i = 0; i < buttons.size(); ++i) {
        if (auto* button = qobject_cast<QToolButton*>(buttons[i])) {
            m_button_packets.emplace_back(button, i);
        }
    }
}

int MonomerSymbolPopup::getButtonIDToCheck()
{
    auto* model = getModel();
    if (model == nullptr || model->getMonomerToolType() != m_page ||
        model->getDrawTool() != DrawTool::MONOMER) {
        return -1;
    }
    // Note that the Monomer Database popup's table lists the non-native analogs
    // in the popups, but choosing one from the table activates it through its
    // button, so it never becomes the active database monomer
    QString symbol;
    if (m_page == MonomerToolType::AMINO_ACID) {
        symbol = model->getValueString(ModelKey::AMINO_ACID_SYMBOL);
    } else {
        symbol = model->getValue(ModelKey::NUCLEIC_ACID_SYMBOL)
                     .value<NucleicAcidMutation>()
                     .symbol;
    }
    return getIdForMonomer(
               {symbol.toStdString(), get_page_settings(m_page).chain_type})
        .value_or(-1);
}

} // namespace sketcher
} // namespace schrodinger

#include "schrodinger/sketcher/widget/monomer_symbol_popup.moc"
