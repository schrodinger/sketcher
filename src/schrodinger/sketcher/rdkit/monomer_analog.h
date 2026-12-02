#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/rdkit/monomeric.h"

namespace RDKit
{
class Atom;
} // namespace RDKit

namespace schrodinger
{
namespace sketcher
{

using AnalogMap =
    std::unordered_map<std::string, std::vector<rdkit_extensions::MonomerInfo>>;

/**
 * One unit of work for `MolModel::mutateMonomers`: a set of atoms that
 * should all be mutated to the same target HELM symbol.
 */
struct MonomerMutation {
    std::unordered_set<const RDKit::Atom*> atoms;
    std::string helm_symbol;
};

/**
 * True iff `atoms` is non-empty and every atom has the given monomer type.
 * Empty returns false (gates menu actions: nothing-to-act-on must be false).
 */
SKETCHER_API bool
all_monomers_have_type(const std::unordered_set<const RDKit::Atom*>& atoms,
                       MonomerType type);

/**
 * True iff every atom in `atoms` is currently a D-form residue.
 */
SKETCHER_API bool
all_residues_are_d_form(const std::unordered_set<const RDKit::Atom*>& atoms);

/**
 * `dFoo` is the D-form of `Foo` iff both exist as PEPTIDEs and share the
 * same NATURAL_ANALOG. Prefix alone is unsafe — a custom DB could name
 * an entry `dXyz` with no semantic link to `Xyz`.
 */
SKETCHER_API bool is_d_form(std::string_view sym);

/**
 * Sugar parallel of `is_d_form`: `dX` is the deoxy form of `X` iff both
 * exist in the DB and share the same NATURAL_ANALOG.
 */
SKETCHER_API bool is_deoxy_sugar(std::string_view sym);

/**
 * The L↔D toggle target for `sym`, or nullopt when no DB-corroborated
 * counterpart exists (would silently change chemistry otherwise).
 */
SKETCHER_API std::optional<std::string>
toggle_d_form_symbol(std::string_view sym);

/**
 * The R↔dR toggle target for `sym`, or nullopt when the candidate is
 * missing or has a different NATURAL_ANALOG.
 */
SKETCHER_API std::optional<std::string>
toggle_sugar_symbol(std::string_view sym);

/**
 * Build the per-target-symbol mutation batch for the D-form toggle.
 * Atoms already at the target form are skipped; atoms whose toggle has
 * no DB counterpart are dropped. One MonomerMutation per distinct target
 * symbol.
 */
SKETCHER_API std::vector<MonomerMutation>
build_d_form_batch(const std::unordered_set<const RDKit::Atom*>& atoms,
                   bool target_d_form);

/**
 * Sugar-toggle batch with direction fixed by the caller. Skips atoms
 * already at `target_sym` and atoms whose toggle leads elsewhere.
 */
SKETCHER_API std::vector<MonomerMutation>
build_sugar_toggle_batch(const std::unordered_set<const RDKit::Atom*>& atoms,
                         const std::string& target_sym);

/**
 * Filter to the atoms whose current symbol differs from `target` — avoids
 * pushing a no-op mutation (and a useless undo entry).
 */
SKETCHER_API std::unordered_set<const RDKit::Atom*>
atoms_needing_mutation(const std::unordered_set<const RDKit::Atom*>& atoms,
                       std::string_view target);

/**
 * NA analogs keyed by natural-analog symbol, merged across RNA and DNA
 * chain types and deduped by analog symbol — custom DBs may register
 * variants under either polymer type.
 */
SKETCHER_API AnalogMap get_merged_na_analogs();

/**
 * @param symbol The symbol of a standard monomer button in the monomer tool
 * widget
 * @param chain_type The chain type of the button's monomer
 * @return the natural analog that the button's monomers share. This is the
 * button's own symbol, except for the nucleic acid dR button, which uses R
 * (since dR has NATURAL_ANALOG=R). The exception never applies to peptides,
 * where dR is D-arginine.
 */
SKETCHER_API std::string
get_natural_analog_for_button(const std::string& symbol,
                              rdkit_extensions::ChainType chain_type);

/**
 * Build the analog symbol list for a standard monomer button in the monomer
 * tool widget: the monomers keyed by the button's natural analog (see
 * get_natural_analog_for_button()) in `analogs_by_natural_analog`, excluding
 * the button's own symbol. For a button whose natural analog isn't its own
 * symbol (i.e. the nucleic acid dR button), that natural analog (R) comes
 * first.
 * @param symbol The symbol of the button's standard monomer
 * @param chain_type The chain type of the button's monomer
 * @param analogs_by_natural_analog The monomers of that chain type keyed by
 * natural analog, e.g. from MonomerDatabase::getCoreMonomersByNaturalAnalog()
 */
SKETCHER_API std::vector<std::string>
get_analogs_for_button(const std::string& symbol,
                       rdkit_extensions::ChainType chain_type,
                       const AnalogMap& analogs_by_natural_analog);

} // namespace sketcher
} // namespace schrodinger
