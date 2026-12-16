#include "schrodinger/sketcher/menu/monomer_context_menu.h"

#include <algorithm>
#include <string>

#include <QAction>
#include <QMenu>
#include <QWidgetAction>
#include <rdkit/GraphMol/Atom.h>

#include "schrodinger/sketcher/dialog/file_import_export.h"
#include "schrodinger/sketcher/model/sketcher_model.h"
#include "schrodinger/sketcher/rdkit/monomer_analog.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"
#include "schrodinger/sketcher/widget/monomer_database_popup.h"

namespace schrodinger
{
namespace sketcher
{

// True when every selected monomer is part of a nucleic acid chain (no
// peptides, no CHEM) AND at least one is an NA base — the gate for the
// "Add Complementary Sequence" action visibility.
static bool na_selection_with_at_least_one_base(
    const std::unordered_set<const RDKit::Atom*>& atoms)
{
    // Any non-NA monomer type (peptide, CHEM, or an unknown future variant)
    // disqualifies the whole selection.
    auto is_na_monomer = [](const RDKit::Atom* a) {
        switch (get_monomer_type(a)) {
            case MonomerType::NA_BASE:
            case MonomerType::NA_SUGAR:
            case MonomerType::NA_PHOSPHATE:
                return true;
            default:
                return false;
        }
    };
    auto is_na_base = [](const RDKit::Atom* a) {
        return get_monomer_type(a) == MonomerType::NA_BASE;
    };
    // any_of is false for an empty selection, so no explicit empty guard.
    return std::ranges::all_of(atoms, is_na_monomer) &&
           std::ranges::any_of(atoms, is_na_base);
}

// Filter the menu's selection down to NA bases whose symbol has a
// Watson-Crick complement. Used to drive both the "enabled" state of
// the action and the payload of the emitted signal.
static std::unordered_set<const RDKit::Atom*>
complementable_bases(const std::unordered_set<const RDKit::Atom*>& atoms)
{
    std::unordered_set<const RDKit::Atom*> out;
    for (const auto* a : atoms) {
        if (get_monomer_type(a) != MonomerType::NA_BASE) {
            continue;
        }
        if (na_base_has_complement(get_monomer_res_name(a))) {
            out.insert(a);
        }
    }
    return out;
}

MonomerContextMenu::MonomerContextMenu(QWidget* parent) :
    AbstractContextMenu(parent)
{
    setTitle("Monomer");
    createMutateResidueSubMenu();
    createEditStructureAction();
    createSetDFormAction();
    createProtonateAction();
    createMutateBaseSubMenu();
    createSugarToggleAction();
    createAddComplementaryStrandAction();
    createDeleteAction();
    refreshDatabaseEntries();
    m_database_connection =
        rdkit_extensions::MonomerDatabase::instance().subscribeToChanges(
            [this]() {
                QMetaObject::invokeMethod(
                    this, &MonomerContextMenu::refreshDatabaseEntries,
                    Qt::AutoConnection);
            });
}

using Polymer = MonomerDbPolymerType;
using Chain = rdkit_extensions::ChainType;

void MonomerContextMenu::requestMutation(const std::string& symbol)
{
    auto targets = atoms_needing_mutation(m_atoms, symbol);
    if (!targets.empty()) {
        emit mutateMonomerRequested({{std::move(targets), symbol}}, {});
    }
}

void MonomerContextMenu::createMutateResidueSubMenu()
{
    m_mutate_residue_menu = addMenu("Mutate Residue");
    const auto analogs = rdkit_extensions::MonomerDatabase::instance()
                             .getCoreMonomersByNaturalAnalog(Chain::PEPTIDE);
    for (auto tool : AMINO_ACID_TOOL_DISPLAY_ORDER) {
        const auto& symbol = AMINO_ACID_TOOL_TO_RES_NAME.at(tool);
        const auto& name = AMINO_ACID_TOOL_TO_FULL_NAME.at(tool);
        const auto title = QString::fromStdString(name + " (" + symbol + ")");
        if (tool == AminoAcidTool::UNK) {
            m_mutate_residue_menu->addAction(
                title, this, [this, symbol]() { requestMutation(symbol); });
            m_direct_peptides.insert(symbol);
        } else {
            addFamily(m_mutate_residue_menu->addMenu(title), symbol,
                      MonomerType::PEPTIDE, analogs);
        }
    }
    addDatabaseMenu(m_mutate_residue_menu, MonomerType::PEPTIDE, {});
}

void MonomerContextMenu::createMutateBaseSubMenu()
{
    m_mutate_base_menu = addMenu("Mutate Base");
    const auto analogs = rdkit_extensions::MonomerDatabase::instance()
                             .getCoreMonomersByNaturalAnalog(Chain::RNA);
    for (auto tool : NA_BASE_DISPLAY_ORDER) {
        const auto& symbol = NUCLEIC_ACID_TOOL_TO_RES_NAME.at(tool);
        const auto& name = NA_BASE_TO_FULL_NAME.at(tool);
        auto* menu = m_mutate_base_menu->addMenu(
            QString::fromStdString(name + " (" + symbol + ")"));
        addFamily(menu, symbol, MonomerType::NA_BASE, analogs);
    }
    addDatabaseMenu(m_mutate_base_menu, MonomerType::NA_BASE, {});
    addFamily(addMenu("Mutate Sugar"), "R", MonomerType::NA_SUGAR, analogs);
    addFamily(addMenu("Mutate Phosphate"), "P", MonomerType::NA_PHOSPHATE,
              analogs);
}

void MonomerContextMenu::addFamily(QMenu* menu, const std::string& standard,
                                   MonomerType type, const AnalogMap& analogs)
{
    const auto chain =
        type == MonomerType::PEPTIDE ? Chain::PEPTIDE : Chain::RNA;
    auto symbols = get_analogs_for_button(standard, chain, analogs);
    std::ranges::sort(symbols);
    symbols.insert(symbols.begin(), standard);
    for (const auto& symbol : symbols) {
        auto label = QString::fromStdString(symbol);
        if (symbol != standard &&
            !(type == MonomerType::NA_SUGAR && symbol == "dR")) {
            const auto& family = analogs.at(standard);
            const auto it = std::ranges::find(
                family, symbol, &rdkit_extensions::MonomerInfo::symbol);
            if (it != family.end() && it->name && !it->name->empty()) {
                label +=
                    QString(" — %1").arg(QString::fromStdString(*it->name));
            }
        }
        menu->addAction(label, this,
                        [this, symbol]() { requestMutation(symbol); });
    }
    if (type == MonomerType::PEPTIDE) {
        m_direct_peptides.insert(symbols.begin(), symbols.end());
    } else if (type == MonomerType::NA_BASE) {
        m_direct_bases.insert(symbols.begin(), symbols.end());
    }
    addDatabaseMenu(menu, type, standard, symbols);
}

void MonomerContextMenu::addDatabaseMenu(
    QMenu* parent, MonomerType type, const std::string& analog,
    const std::vector<std::string>& symbols)
{
    const auto polymer =
        type == MonomerType::PEPTIDE ? Polymer::PEPTIDE : Polymer::NUCLEIC_ACID;
    auto filter = analog.empty()
                      ? MonomerDatabaseFilter(polymer)
                      : make_natural_analog_filter(
                            polymer, NaturalAnalogFilter::SPECIFIC, analog);
    auto* separator = analog.empty() ? parent->addSeparator() : nullptr;
    auto add_browser = [this, filter, type, &analog](QMenu* owner) {
        auto* menu =
            owner->addMenu(analog.empty() ? "Other..." : "Other Analog...");
        connect(menu, &QMenu::aboutToShow, this, [this, menu, filter, type]() {
            prepareDatabaseMenu(menu, filter, type);
        });
        return menu->menuAction();
    };
    auto* action = add_browser(parent);
    QAction* direct = nullptr;
    if (type == MonomerType::NA_SUGAR || type == MonomerType::NA_PHOSPHATE) {
        direct = add_browser(this);
    }
    m_database_entries.push_back(
        {parent, action, separator, direct, type, {polymer, analog}, symbols});
}

void MonomerContextMenu::refreshDatabaseEntries()
{
    const auto& db = rdkit_extensions::MonomerDatabase::instance();
    const auto rows = get_monomer_database_table_monomers(
        db.getCustomMonomers(), db.getCoreMonomers());
    const auto grouped = get_symbols_by_natural_analog(rows);
    // Keep custom database scans off the context-menu opening path.
    for (auto& entry : m_database_entries) {
        if (entry.separator) {
            const auto& known = entry.type == MonomerType::PEPTIDE
                                    ? m_direct_peptides
                                    : m_direct_bases;
            entry.available = std::ranges::any_of(rows, [&](const auto& info) {
                return get_monomer_db_polymer_type(info) == entry.key.first &&
                       info.symbol && !known.contains(*info.symbol) &&
                       matches_mutation_type(info, entry.type);
            });
            entry.separator->setVisible(entry.available);
        } else {
            entry.available =
                has_extra_analogs(grouped, entry.key, entry.symbols);
        }
        entry.action->setVisible(entry.available);
    }
}

void MonomerContextMenu::updateBackboneMenus()
{
    for (const auto& entry : m_database_entries) {
        if (!entry.direct) {
            continue;
        }
        const bool applicable = all_monomers_have_type(m_atoms, entry.type);
        const size_t standard_count =
            entry.type == MonomerType::NA_SUGAR ? 2 : 1;
        const bool show_family =
            applicable &&
            (entry.symbols.size() > standard_count ||
             std::ranges::any_of(m_atoms, [&](const auto* atom) {
                 return std::ranges::find(entry.symbols,
                                          get_monomer_res_name(atom)) ==
                        entry.symbols.end();
             }));
        entry.parent->menuAction()->setVisible(show_family);
        entry.direct->setVisible(applicable && !show_family && entry.available);
    }
}

void MonomerContextMenu::setLoadDatabaseVisible(bool visible)
{
    m_load_visible = visible;
    if (m_database_action) {
        static_cast<MonomerDatabasePopup*>(m_database_action->defaultWidget())
            ->setLoadDatabaseVisible(visible);
    }
}

void MonomerContextMenu::prepareDatabaseMenu(
    QMenu* menu, const MonomerDatabaseFilter& filter, MonomerType type)
{
    // Only one submenu can use the browser at a time. Release it from the
    // previous menu before attaching it to the new one.
    if (!m_database_action) {
        m_database_action = new QWidgetAction(this);
        auto* browser = new MonomerDatabasePopup(nullptr, nullptr, this);
        browser->setLoadDatabaseVisible(m_load_visible);
        m_database_action->setDefaultWidget(browser);
        connect(browser, &MonomerDatabasePopup::monomerChosen, this,
                [this](const auto& monomer) {
                    if (!all_monomers_have_type(
                            m_atoms, get_monomer_type(monomer.symbol,
                                                      monomer.chain_type))) {
                        return;
                    }
                    m_database_action->trigger();
                    requestMutation(monomer.symbol);
                });
        connect(browser, &MonomerDatabasePopup::loadRequested, this, [this]() {
            m_database_action->trigger();
            load_monomer_database_from_file(parentWidget());
        });
    }
    auto* browser =
        static_cast<MonomerDatabasePopup*>(m_database_action->defaultWidget());
    if (auto* previous = browser->parentWidget()) {
        previous->removeAction(m_database_action);
    }
    browser->prepareForMenu(filter, type, menu);
    menu->addAction(m_database_action);
}

void MonomerContextMenu::createEditStructureAction()
{
    m_edit_structure_action = addAction("Edit Structure...", this, [this]() {
        if (m_atoms.size() != 1 || !m_bonds.empty()) {
            return;
        }
        emit editStructureRequested(*m_atoms.begin());
    });
}

void MonomerContextMenu::createSetDFormAction()
{
    m_set_d_form_action = addAction("Set D-Form", this, [this]() {
        const bool target_d_form = !all_residues_are_d_form(m_atoms);
        auto batch = build_d_form_batch(m_atoms, target_d_form);
        if (batch.empty()) {
            return;
        }
        emit mutateMonomerRequested(
            std::move(batch), target_d_form ? "Set D-Form" : "Set L-Form");
    });
}

void MonomerContextMenu::createProtonateAction()
{
    // Placeholder for a future SKETCH-2648 phase — the monomer DB has
    // no protonated/deprotonated symbol pairs today, so there's nothing
    // to wire. Shown disabled to reserve the slot per the spec mockup.
    m_protonate_action = addAction("Protonate");
    m_protonate_action->setEnabled(false);
}

void MonomerContextMenu::createSugarToggleAction()
{
    m_sugar_toggle_action = addAction("Change R to dR", this, [this]() {
        if (m_primary_atom == nullptr) {
            return;
        }
        const auto target =
            toggle_sugar_symbol(get_monomer_res_name(m_primary_atom));
        if (!target) {
            return;
        }
        auto batch = build_sugar_toggle_batch(m_atoms, *target);
        if (batch.empty()) {
            return;
        }
        const auto from = get_monomer_res_name(m_primary_atom);
        const auto description = QString("Change %1 to %2")
                                     .arg(QString::fromStdString(from))
                                     .arg(QString::fromStdString(*target));
        emit mutateMonomerRequested(std::move(batch), description);
    });
}

void MonomerContextMenu::createAddComplementaryStrandAction()
{
    m_add_complement_action =
        addAction("Add Complementary Sequence", this, [this]() {
            // Reuse the set computed in updateActions() rather than walking
            // the selection a third time.
            if (m_complement_bases.empty()) {
                return;
            }
            emit addComplementaryStrandRequested(m_complement_bases);
        });
}

void MonomerContextMenu::createDeleteAction()
{
    addAction("Delete", this, [this]() { emit deleteRequested(m_atoms); });
}

void MonomerContextMenu::updateActions()
{
    const bool all_peptide =
        all_monomers_have_type(m_atoms, MonomerType::PEPTIDE);
    const bool all_na_base =
        all_monomers_have_type(m_atoms, MonomerType::NA_BASE);
    const bool all_na_sugar =
        all_monomers_have_type(m_atoms, MonomerType::NA_SUGAR);

    m_mutate_residue_menu->menuAction()->setVisible(all_peptide);
    m_edit_structure_action->setEnabled(m_atoms.size() == 1 && m_bonds.empty());
    m_set_d_form_action->setVisible(all_peptide);
    m_protonate_action->setVisible(all_peptide);
    m_mutate_base_menu->menuAction()->setVisible(all_na_base);
    m_sugar_toggle_action->setVisible(all_na_sugar);
    updateBackboneMenus();

    m_complement_bases = complementable_bases(m_atoms);
    const bool na_with_base = na_selection_with_at_least_one_base(m_atoms);
    m_add_complement_action->setVisible(na_with_base);
    // Enabled iff at least one selected base has a Watson-Crick complement
    // symbol; DB-level validation happens model-side.
    m_add_complement_action->setEnabled(na_with_base &&
                                        !m_complement_bases.empty());

    if (all_peptide) {
        bool any_d_form_toggleable = false;
        for (const auto* a : m_atoms) {
            if (toggle_d_form_symbol(get_monomer_res_name(a)).has_value()) {
                any_d_form_toggleable = true;
                break;
            }
        }
        const bool target_d_form = !all_residues_are_d_form(m_atoms);
        m_set_d_form_action->setText(target_d_form ? "Set D-Form"
                                                   : "Set L-Form");
        m_set_d_form_action->setEnabled(any_d_form_toggleable);
    }

    if (all_na_sugar) {
        // Direction comes from the right-clicked atom so a mixed {R, dR}
        // selection acts on whatever the user clicked. Disabled when the
        // primary atom is unavailable — no unambiguous direction.
        std::optional<std::string> target;
        std::string from;
        if (m_primary_atom != nullptr &&
            get_monomer_type(m_primary_atom) == MonomerType::NA_SUGAR) {
            from = get_monomer_res_name(m_primary_atom);
            target = toggle_sugar_symbol(from);
        }
        if (target) {
            m_sugar_toggle_action->setText(
                QString("Change %1 to %2")
                    .arg(QString::fromStdString(from))
                    .arg(QString::fromStdString(*target)));
            m_sugar_toggle_action->setEnabled(
                !build_sugar_toggle_batch(m_atoms, *target).empty());
        } else {
            m_sugar_toggle_action->setText("Change R to dR");
            m_sugar_toggle_action->setEnabled(false);
        }
    }
}

} // namespace sketcher
} // namespace schrodinger

#include "schrodinger/sketcher/menu/monomer_context_menu.moc"
