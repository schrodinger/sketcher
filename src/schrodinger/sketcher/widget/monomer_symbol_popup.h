#pragma once

#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/model/monomer_database_filter.h"
#include "schrodinger/sketcher/widget/modular_popup.h"

class QToolButton;

namespace schrodinger
{
namespace sketcher
{

enum class MonomerToolType;

/**
 * The long-press popup of a standard monomer button in the monomer tool
 * widget.
 *
 * The popup's monomers are fixed at construction: the button's standard
 * monomer (ID 0), followed by its analogs (IDs 1+), which are expected to be
 * the core monomers with that natural analog. Loading a custom monomer database
 * never adds, removes or reorders them. Their tooltips show the effective
 * (custom-first) definitions, since that's what gets drawn, so they follow the
 * database. The tooltips are empty until updateFromDatabase() is first called.
 *
 * The popup also has a Monomer Database entry (`analog_monomer_db_btn`) after
 * the monomers. It isn't a selectable monomer: clicking it closes this popup
 * and emits monomerDatabaseRequested() to open the Monomer Database popup
 * filtered to this popup's polymer type and natural analog. The entry is only
 * shown when that filter matches at least one monomer in the Monomer Database
 * popup's table that isn't one of this popup's monomers, so it's hidden until
 * updateFromDatabase() is first called. (The table lists the non-native
 * analogs, such as dA, so the filter normally matches this popup's analogs.
 * The entry is only useful if it would show something more.)
 */
class SKETCHER_API MonomerSymbolPopup : public ModularPopup
{
    Q_OBJECT
  public:
    /**
     * @param page The side bar page that the popup's button is on
     * @param standard_symbol The symbol of the button's standard monomer
     * @param analog_symbols The symbols of the standard monomer's analogs
     * @param parent The parent widget
     */
    MonomerSymbolPopup(MonomerToolType page, const std::string& standard_symbol,
                       const std::vector<std::string>& analog_symbols,
                       QWidget* parent = nullptr);

    /**
     * @return The HELM symbol for the given button ID, or an empty string if
     * there's no such button
     */
    QString getSymbolForId(int id) const;

    /**
     * @return The button ID of the given monomer, or nullopt if it isn't one of
     * this popup's monomers
     */
    std::optional<int>
    getIdForMonomer(const rdkit_extensions::MonomerID& monomer) const;

    /**
     * Update the monomers' tooltips from their effective (custom-first)
     * definitions, and show the Monomer Database entry only if its filter (see
     * getMonomerDatabaseFilter()) matches any of the monomers in the Monomer
     * Database popup's table other than this popup's own monomers. If the
     * popup is open, it's resized to fit. This must be called once after
     * construction, and again whenever the monomer database changes.
     *
     * Note that this never changes the popup's monomers or which one is
     * checked.
     *
     * @param table_symbols The symbols of the monomers in the Monomer Database
     * popup's table, grouped by polymer type and natural analog, i.e.
     * get_symbols_by_natural_analog() of get_monomer_database_table_monomers()
     */
    void updateFromDatabase(const SymbolsByNaturalAnalog& table_symbols);

    /**
     * @return The filter that the Monomer Database entry opens the Monomer
     * Database popup with, which matches this popup's polymer type and natural
     * analog
     */
    MonomerDatabaseFilter getMonomerDatabaseFilter() const;

    /**
     * @return Whether there's nothing in the popup to choose other than the
     * standard monomer, i.e. there are no analogs and the Monomer Database
     * entry is hidden
     */
    bool isEmpty() const;

  signals:
    /**
     * Emitted when the user clicks the Monomer Database entry
     * @param filter The filter to open the Monomer Database popup with, i.e.
     * getMonomerDatabaseFilter()
     */
    void monomerDatabaseRequested(const MonomerDatabaseFilter& filter);

  protected:
    void generateButtonPackets() override;
    int getButtonIDToCheck() override;

  private:
    /**
     * Set each monomer's tooltip to its effective (custom-first) name
     */
    void updateToolTips();

    /**
     * Close the popup and request the Monomer Database popup
     */
    void onMonomerDatabaseButtonClicked();

    MonomerToolType m_page;
    /// The natural analog that the Monomer Database entry filters by. This is
    /// normally the standard symbol, but it's R for dR.
    std::string m_natural_analog;
    std::unordered_map<int, rdkit_extensions::MonomerID> m_id_to_monomer;
    QToolButton* m_monomer_db_button = nullptr;
};

} // namespace sketcher
} // namespace schrodinger
