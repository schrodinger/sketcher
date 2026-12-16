#pragma once

#include <unordered_set>
#include <vector>

#include <boost/signals2/connection.hpp>
#include <QString>

#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/menu/abstract_context_menu.h"
#include "schrodinger/sketcher/model/monomer_database_filter.h"
#include "schrodinger/sketcher/rdkit/monomer_analog.h"

class QAction;
class QMenu;
class QWidgetAction;

namespace RDKit
{
class Atom;
} // namespace RDKit

namespace schrodinger
{
namespace sketcher
{

/**
 * Context menu for monomer beads. Dispatches by monomer type:
 *   - PEPTIDE: Mutate Residue, Edit Structure, Set D/L-Form, Protonate (stub),
 *     Delete
 *   - NA_BASE: Mutate Base (A/C/G/U/T + DB analogs), Edit Structure, Delete
 *   - NA_SUGAR: Mutate Sugar or Other Analog, Change R↔dR, Edit Structure,
 *     Delete
 *   - NA_PHOSPHATE: Mutate Phosphate or Other Analog, Edit Structure, Delete
 *   - CHEM: Edit Structure, Delete
 */
class SKETCHER_API MonomerContextMenu : public AbstractContextMenu
{
    Q_OBJECT
  public:
    MonomerContextMenu(QWidget* parent = nullptr);
    void setLoadDatabaseVisible(bool visible);

  signals:
    void deleteRequested(const std::unordered_set<const RDKit::Atom*>& atoms);

    void editStructureRequested(const RDKit::Atom* atom);

    /**
     * @brief Mutate one or more groups of monomers in a single user action.
     * @param mutations is a list of (atoms, target HELM symbol) pairs
     * @param description is the undo-stack label the receiver should use
     * when coalescing a multi-pair batch into one undo entry.
     */
    void mutateMonomerRequested(std::vector<MonomerMutation> mutations,
                                QString description);

    // `bases` holds raw atom pointers into the live molecule, so the receiver
    // must consume them before it starts mutating the molecule.
    void addComplementaryStrandRequested(
        const std::unordered_set<const RDKit::Atom*>& bases);

  protected:
    void updateActions() override;

  private:
    struct DatabaseEntry {
        QMenu* parent;
        QAction* action;
        QAction* separator;
        QAction* direct;
        MonomerType type;
        PolymerTypeAndNaturalAnalog key;
        std::vector<std::string> symbols;
        bool available = false;
    };

    void requestMutation(const std::string& symbol);
    void addFamily(QMenu* menu, const std::string& standard, MonomerType type,
                   const AnalogMap& analogs);
    void addDatabaseMenu(QMenu* parent, MonomerType type,
                         const std::string& analog,
                         const std::vector<std::string>& symbols = {});
    void prepareDatabaseMenu(QMenu* menu, const MonomerDatabaseFilter& filter,
                             MonomerType type);
    void refreshDatabaseEntries();
    void updateBackboneMenus();

    std::vector<DatabaseEntry> m_database_entries;
    std::unordered_set<std::string> m_direct_peptides;
    std::unordered_set<std::string> m_direct_bases;
    QWidgetAction* m_database_action = nullptr;
    bool m_load_visible = true;
    boost::signals2::scoped_connection m_database_connection;

    void createMutateResidueSubMenu();
    void createEditStructureAction();
    void createSetDFormAction();
    void createProtonateAction();
    void createMutateBaseSubMenu();
    void createSugarToggleAction();
    void createAddComplementaryStrandAction();
    void createDeleteAction();

    QMenu* m_mutate_residue_menu = nullptr;
    QAction* m_edit_structure_action = nullptr;
    QAction* m_set_d_form_action = nullptr;
    QAction* m_protonate_action = nullptr;
    QMenu* m_mutate_base_menu = nullptr;
    QAction* m_sugar_toggle_action = nullptr;
    QAction* m_add_complement_action = nullptr;

    // Bases from the current selection that have a Watson-Crick complement.
    // Computed once per updateActions() and reused both to set the action's
    // enabled state and as the payload when the action is triggered.
    std::unordered_set<const RDKit::Atom*> m_complement_bases;
};

} // namespace sketcher
} // namespace schrodinger
