#pragma once

#include <unordered_map>

#include <QString>

namespace schrodinger
{
namespace sketcher
{

/// The background color of a checked tool button or a selected table row
const QString CHECKED_BACKGROUND_COLOR{"#d4e6f1"};

/// The background color of a hovered tool button
const QString HOVER_BACKGROUND_COLOR{"#edf7fc"};

/// The background color of the current table row when it isn't selected. The
/// current row is only relevant when the monomer database table is in mutation
/// mode (i.e. there's a selection in the Sketcher canvas). In that case, we
/// don't select rows since we can't switch the scene tool, but we use the
/// current row to give visual feedback in response to a click or keyboard
/// navigation. This is a very faded (i.e. lowered saturation) version of
/// HOVER_BACKGROUND_COLOR.
const QString CURRENT_TABLE_ROW_COLOR{"#f1f6f8"};

/// The text color for informational or status text
const QString INFO_TEXT_COLOR{"#666666"};

/// The background color of a popup's title bar, which is also the popup's
/// outline color
const QString POPUP_TITLE_BAR_COLOR{"#666666"};

/// The translucent haze drawn over a widget that is blocked by a modal dialog
/// (black at 25% opacity)
const QString MODAL_DIALOG_HAZE_STYLE{
    "QWidget { background-color: rgba(0, 0, 0, 64); }"};

const QString SKETCHER_WIDGET_STYLE{
    "schrodinger--sketcher--SketcherWidget { background-color: white; }"
    "schrodinger--sketcher--View { background: transparent; }"
    "schrodinger--sketcher--ModularPopup { background-color: white; }"
    "QToolButton { border: none; }"
    "QToolButton:disabled { color: #E4E4E4; }"
    "QToolButton:checked { background-color: " +
    CHECKED_BACKGROUND_COLOR +
    "; }"
    "QToolButton:hover:!checked { background-color: " +
    HOVER_BACKGROUND_COLOR + "; }"};

const QString SELECTION_ACTIVE_STYLE{
    "QWidget { background-color: #f3f6f0; }"
    "QToolButton:checked { background-color: " +
    CHECKED_BACKGROUND_COLOR +
    "; }"
    "QToolButton:hover:!checked { background-color: #e3ebda; }"};

const QString TOOL_BUTTON_CORNER_ARROW_STYLE{
    "QToolButton {"
    " border : none;"
    " padding: 0px;"
    " margin: 0px;"
    " spacing: 0px; }"
    " QToolButton::menu-indicator {"
    " image: url(\":icons/menu_corner_arrow.svg\");"
    " subcontrol-position: right bottom;"
    " subcontrol-origin: padding;"
    " left: -2px; }"
    "QToolButton::menu-indicator:disabled { color: #E4E4E4; "
    " image: url(\":icons/menu_corner_arrow_dis.svg\"); }"};

const QString PALETTE_TITLE_STYLE{
    "QLabel { font-size: 9px; font-weight: bold; color: #666666; }"
    "QLabel:disabled { color: #E4E4E4; }"};

const QString TEXT_LINK_STYLE{
    "QToolButton { font-size: 10px; font-weight: bold; color: #3d5d71; }"
    "QToolButton:disabled { color: #E4E4E4; }"
    "QToolButton:hover { color: #5b8aa8; background-color: transparent; }"};

/**
 * A text link that uses a larger font (12 px instead of 10 px) and a brighter
 * blue
 */
const QString BRIGHTER_TEXT_LINK_STYLE{
    "QToolButton { font-size: 12px; font-weight: bold; color: #009ec3; }"
    "QToolButton:disabled { color: #E4E4E4; }"
    "QToolButton:hover { color: #00b6e0; background-color: transparent; }"};

const QString ATOM_ELEMENT_OR_MONOMER_STYLE{
    "QToolButton { font-size: 14px; font-weight: bold; color: #333333; }"
    "QToolButton:disabled { color: #E4E4E4; }"};

const QString CUSTOM_MONOMER_BUTTON_STYLE{
    "QToolButton { font-size: 10pt; font-weight: bold; color: #333333; }"
    "QToolButton:disabled { color: #E4E4E4; }"};

/// Minimum label length that requires the compact style
constexpr int COMPACT_STYLE_MIN_LENGTH = 3;

/// style with reduced padding to fit longer labels (e.g. "meW")
const QString ATOM_ELEMENT_OR_MONOMER_COMPACT_STYLE{
    "QToolButton { font-size: 10px; font-weight: bold; color: #333333; "
    "padding: 1px; }"
    "QToolButton:disabled { color: #E4E4E4; }"};

/**
 * @return The style for a button labeled with an element or monomer symbol,
 * which is compact for labels that are too long for the normal style
 */
inline const QString& get_atom_element_or_monomer_style(const qsizetype length)
{
    return length >= COMPACT_STYLE_MIN_LENGTH
               ? ATOM_ELEMENT_OR_MONOMER_COMPACT_STYLE
               : ATOM_ELEMENT_OR_MONOMER_STYLE;
}

/// style for an unknown monomer (e.g. amino acid X or nucleotide N)
const QString UNKNOWN_MONOMER_STYLE{
    "QToolButton { font-size: 14px; font-weight: bold; font-style: italic; "
    "color: #606060; }"
    "QToolButton:disabled { color: #E4E4E4; }"};

const QString ATOM_QUERY_STYLE{
    "QLabel { font-size: 7px; font-style: italic; color: #666666; }"
    "QToolButton { font-size: 14px; font-weight: bold; font-style: italic; "
    "color: #606060; }"
    "QToolButton:disabled { color: #E4E4E4; }"};

const QString PERIODIC_TABLE_STYLE{
    "#PeriodicTableForm { background-color:white }"
    "QToolButton { font-size: 10px; color: black; border-style: none; "
    "    min-width: 21px; max-width:21px; min-height:21px; max-height:21px; }"
    "QToolButton[class='hydrogen'] { background-color: #b2bcc2; }"
    "QToolButton[class='alkali_metals'] { background-color: #b7d9ec; }"
    "QToolButton[class='alkaline_earth_metals'] { background-color: #8fbed9; }"
    "QToolButton[class='transition_metals'] { background-color: #f2d2c6; }"
    "QToolButton[class='other_metals'] { background-color: #f2d2c6; }"
    "QToolButton[class='metalloids'] { background-color: #e1baad; }"
    "QToolButton[class='non_metals'] { background-color: #f2e8b7; }"
    "QToolButton[class='halogens'] { background-color: #f2e392; }"
    "QToolButton[class='noble_gases'] { background-color: #eccc75; }"
    "QToolButton[class='lanthanides'] { background-color: #cce5c3; }"
    "QToolButton[class='actinides'] { background-color: #afd1a2; }"
    "QLabel { font-size: 10px; color: black; border-style: none; padding: 0; "
    "}"};

const QString RENDER_OPTIONS_STYLE{
    "QLabel { font-size: 11px; font-style: italic; color: #666666; }"};

const QString RENDER_OPTIONS_POPUP_STYLE{
    "#FileSaveImagePopup { background-color:white }"};

const QString BOND_QUERY_STYLE{
    "QToolButton { font-size: 12px; font-weight: bold; color: #333333; }"};

const QString ENUMERATION_STYLE{
    "QToolButton { font-size: 14px; font-weight: bold; color: #444444; }"
    "QToolButton:disabled { color: #E4E4E4; }"};

/// style for the popup that allows the user to specify a custom nucleotide
const QString CUSTOM_NUCLEOTIDE_STYLE{
    "#CustomNucleotidePopup { background-color:white }"
    "QLabel { font-size: 9px; color: #666666; }"};

// when the atomistic/monomeric toggle buttons are pressed, we want the
// background to be a darker blue than the default coloring
const QString ATOMISTIC_OR_MONOMERIC_BUTTON_STYLE{
    "QToolButton:checked { background-color: #aac7d8; }"};

const QString AMINO_OR_NUCLEIC_TOGGLE_STYLE{
    "QToolButton { font-size: 10px; font-weight: bold; color: #3d5d71; "
    "    background-color: transparent; border: none; }"
    "QToolButton:disabled { color: #E4E4E4; }"
    "QToolButton:!checked:hover { color: #5b8aa8;}"
    "QToolButton:checked { color: #000000;"
    "     border-bottom: 2px solid #333333; }"};

const QString CUSTOM_MONOMER_DIALOG_STYLE{
    "#sketcher_widget_holder { background-color: white; }"};

/// style for the Monomer Database popup. Its title bar is a CustomTitleBar,
/// which styles itself.
const QString MONOMER_DATABASE_POPUP_STYLE{
    "#monomer_db_popup { background-color: white; "
    "    border: 1px solid " +
    POPUP_TITLE_BAR_COLOR +
    "; }"
    "#monomer_db_match_count_lbl, #monomer_db_description_lbl { "
    "    font-size: 11px; font-style: italic; color: " +
    INFO_TEXT_COLOR +
    "; }"
    "#monomer_db_image_frame { background-color: white; "
    "    border: 1px solid #dddddd; border-radius: 6px; }"
    "QTableView { selection-background-color: " +
    CHECKED_BACKGROUND_COLOR + "; selection-color: #333333; }"};

/// style for the Monomer Database popup's filter button when no filtering is
/// applied (i.e. the most permissive filter)
const QString MONOMER_DATABASE_FILTER_BUTTON_STYLE{
    "QToolButton { border: none; background-color: transparent; "
    "    image: url(:icons/filter-menu_lb.png); }"
    "QToolButton:hover { image: url(:icons/filter-menu_lb_hvr.png); }"
    "QToolButton:pressed { image: url(:icons/filter-menu_lb_act.png); }"};

/// style for the Monomer Database popup's filter button when filtering is
/// applied
const QString MONOMER_DATABASE_FILTER_BUTTON_FILTERING_STYLE{
    "QToolButton { border: none; background-color: transparent; "
    "    image: url(:icons/filter-menu_lb_filtering.png); }"};

/// style for the Monomer Database popup's nested filter popup
const QString MONOMER_DATABASE_FILTER_POPUP_STYLE{
    "#monomer_db_filter_popup { background-color: white; "
    "    border: 1px solid " +
    POPUP_TITLE_BAR_COLOR +
    "; }"
    "#filters_applied_lbl { font-size: 11px; font-style: italic; "
    "    color: " +
    INFO_TEXT_COLOR +
    "; }"
    "#filter_close_btn { font-size: 14px; font-weight: bold; "
    "    color: " +
    INFO_TEXT_COLOR +
    "; background-color: transparent; border: none; }"
    "#filter_close_btn:hover { color: #333333; }"};

} // namespace sketcher
} // namespace schrodinger
