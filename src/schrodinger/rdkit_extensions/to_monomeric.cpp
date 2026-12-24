#include "schrodinger/rdkit_extensions/atomistic_conversions.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <iterator>
#include <map>
#include <memory>
#include <optional>
#include <queue>
#include <set>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include <boost/json.hpp>
#include <fmt/format.h>
#include <fmt/ranges.h>

#include <rdkit/GraphMol/RWMol.h>
#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/MolOps.h>
#include <rdkit/GraphMol/MonomerInfo.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/SmilesParse/SmilesWrite.h>
#include <rdkit/GraphMol/SmilesParse/SmartsWrite.h>
#include <rdkit/GraphMol/Substruct/SubstructMatch.h>
#include <rdkit/GraphMol/SubstanceGroup.h>

#include "schrodinger/rdkit_extensions/monomer_attachment_points.h"
#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_core_query.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/rdkit_extensions/monomer_utils.h"
#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/molops.h"
#include "schrodinger/rdkit_extensions/sup_utils.h"

// Macro for debug prints; enabled by setting SCHRODINGER_DEBUG_TO_MONOMERIC.
#define PRINT(...)                   \
    do {                             \
        if (get_debug()) {           \
            fmt::print(__VA_ARGS__); \
            std::fflush(stdout);     \
        }                            \
    } while (0)

namespace schrodinger
{
namespace rdkit_extensions
{

namespace
{

static constexpr const char* MONOMER_IDX{"monomerIndex"};
static constexpr const char* MONOMER_MAP_NUM{"monomerMapNumber"};
static constexpr const char* REFERENCE_IDX{"referenceIndex"};
static constexpr const char* ATTACH_NUM{
    "attachNumber"}; // Whether an atom corresponds to R1, R2, or R3
static constexpr const char* HELM_SYMBOL{"helmSymbol"};
// Atoms of overlapping candidate monomers that were rejected
static constexpr const char* CONTESTED{"contestedMonomerAtom"};

static constexpr int MIN_ATTCHPTS = 2;
static constexpr int SIDECHAIN_ATTCHPT = 8;
static constexpr int TERMINAL_ATTCHPT = 9;

// std::map to allow sequential/ordered iteration
using ChainsAndResidues =
    std::map<std::string,
             std::map<std::pair<int, std::string>, std::vector<unsigned int>>>;

bool get_debug()
{
    // We'll make it static to keep debug prints as cheap as possible, but
    // this means that it's not possible to change the debug state after the
    // first call.
    static bool debug = []() {
        return getenv("SCHRODINGER_DEBUG_TO_MONOMERIC") != nullptr;
    }();
    return debug;
}

ResidueQuery prepare_static_mol_query(const char* smarts_query,
                                      std::string name)
{
    ResidueQuery query;
    query.mol.reset(RDKit::SmartsToMol(smarts_query));
    query.name = std::move(name);
    query.use_chirality = false;
    query.attch_map = make_attch_map(*query.mol);
    return query;
};

// clang-format off
// attachment points 1 and 2 are backbone attachment points,
// 8 is the side chain attachment point, 3 is cysteine's sulfur
static const ResidueQuery CYSTEINE_QUERY{prepare_static_mol_query(
    "[NX3,NX4+:1][CX4H]([CX4H2][S:3])[CX3:2](=[OX1])[O,#7:9]",
    "CYSTEINE")}; // matches C, dC, meC
static const ResidueQuery GENERIC_AMINO_ACID_QUERY{prepare_static_mol_query(
    "[NX3,NX4+:1][CX4H]([*:8])[CX3:2](=[OX1])[O,#7:9]",
    "GENERIC")};
static const ResidueQuery GLYCINE_AMINO_ACID_QUERY{prepare_static_mol_query(
    "[NX3,NX4+:1][CX4H2][CX3:2](=[OX1])[O,#7:9]",
    "GLYCINE")}; // no side chain
// Variants of the above for residues whose carbonyl carbon has no third
// neighbor (no OXT, and the next residue is missing), such as the residue
// before a chain break in an experimental structure. The carbonyl carbon must
// have exactly two heavy-atom neighbors, so that ketones are not matched.
static const ResidueQuery TRUNCATED_CYSTEINE_QUERY{prepare_static_mol_query(
    "[NX3,NX4+:1][CX4H]([CX4H2][S:3])[CX3;D2:2]=[OX1]",
    "TRUNCATED_CYSTEINE")};
static const ResidueQuery TRUNCATED_GENERIC_AMINO_ACID_QUERY{
    prepare_static_mol_query("[NX3,NX4+:1][CX4H]([*:8])[CX3;D2:2]=[OX1]",
                             "TRUNCATED_GENERIC")};
static const ResidueQuery TRUNCATED_GLYCINE_AMINO_ACID_QUERY{
    prepare_static_mol_query("[NX3,NX4+:1][CX4H2][CX3;D2:2]=[OX1]",
                             "TRUNCATED_GLYCINE")};
// clang-format on

static const std::unordered_map<std::string, ChainType> BIOVIA_CHAIN_TYPE_MAP =
    {{"AA", ChainType::PEPTIDE}};

struct MonomerLookupSignature {
    std::vector<unsigned int> atom_indices;
    unsigned int r1;
    unsigned int r2;
    unsigned int r3;
    unsigned int terminal_atom;

    bool operator==(const MonomerLookupSignature&) const = default;
};

struct MonomerMatch {
    std::vector<unsigned int> atom_indices = {}; // atom indices of the match
    std::optional<MonomerID> database_id;
    // Linkage detection can change an attachment after a failed lookup.
    std::optional<MonomerLookupSignature> failed_lookup_signature;
    unsigned int r1 = NO_ATTACHMENT;            // attachment point 1
    unsigned int r2 = NO_ATTACHMENT;            // attachment point 2
    unsigned int r3 = NO_ATTACHMENT;            // attachment point 3
    unsigned int terminal_atom = NO_ATTACHMENT; // terminal OH

    // second attachment point 2; this is used in rare cases where a candidate
    // monomer has two atoms that are connected to r1 in another monomer.
    unsigned int r2prime = NO_ATTACHMENT;
    int chain_idx = 1;
};

using CoreAttachmentMap = std::unordered_map<unsigned int, unsigned int>;

struct MonomerLookupResult {
    MonomerID id;
    std::optional<CoreAttachmentMap> attachment_atoms;
};

/** Cache full database records for the lifetime of one conversion. */
class MonomerInfoCache
{
  public:
    const MonomerInfo& get(const std::string& symbol, ChainType chain_type)
    {
        auto key = std::make_pair(symbol, chain_type);
        auto it = m_infos.find(key);
        if (it == m_infos.end()) {
            auto info =
                MonomerDatabase::instance().getMonomerInfo(symbol, chain_type);
            it = m_infos.emplace(std::move(key), std::move(info)).first;
        }
        return it->second;
    }

  private:
    std::map<std::pair<std::string, ChainType>, MonomerInfo> m_infos;
};

/**
 * Check whether a fragment is exactly the given monomer, as defined by its
 * CORE_SMILES and RGROUPS, and find which atoms are its attachment points.
 *
 * Every combination of the core with or without each of its leaving groups
 * is built (see makeCoreRGroupVariant()); the fragment matches if it has the
 * same number of atoms and bonds as some combination and contains it as a
 * substructure, i.e. the whole fragment matches. Hydrogen counts are not
 * compared; stereochemistry is compared only if use_chirality is true.
 *
 * All matches, across all combinations, must assign each R number to the
 * same atom. If symmetry allows different assignments, or there are too many
 * matches (>= 1000) to check, the result is treated as no match.
 *
 * @param monomer_frag fragment prepared with
 *     prepareMonomerFragmentForCoreMatch(); every atom must have
 *     REFERENCE_IDX (as set by ExtractMolFragment()).
 * @param monomer_info monomer with non-empty CORE_SMILES and RGROUPS.
 * @param use_chirality whether to compare stereochemistry. When true,
 *     combinations where a stereocenter's R-group is absent are skipped,
 *     since its stereo can't be compared across the cut bond.
 * @return map from R number to the attachment atom's index in the original
 *     molecule (REFERENCE_IDX), for every R number in the core; or
 *     std::nullopt if the fragment doesn't match or the match is ambiguous.
 */
std::optional<CoreAttachmentMap>
matchMonomerDefinition(const RDKit::ROMol& monomer_frag,
                       const MonomerInfo& monomer_info,
                       bool use_chirality = true);

struct Linkage {
    unsigned int monomer_idx1;
    unsigned int monomer_idx2;
    unsigned int attach_from; // 1..3, typically
    unsigned int attach_to;   // 1..3, typically

    Linkage(unsigned int idx1, unsigned int idx2, unsigned int from,
            unsigned int to) :
        monomer_idx1(idx1),
        monomer_idx2(idx2),
        attach_from(from),
        attach_to(to)
    {
    }

    std::string to_string() const
    {
        return fmt::format("R{}-R{}", attach_from, attach_to);
    }
};

/**
 * Normalize an extracted residue for matching against CORE_SMILES/RGROUPS
 * variants. ExtractMolFragment() skips sanitization, so refresh the property
 * cache without strict valence checks before removing explicit hydrogens.
 * The database variants are matched without those hydrogens; recomputing
 * aromaticity afterward also makes ring atoms and bonds comparable.
 */
void prepareMonomerFragmentForCoreMatch(RDKit::RWMol& monomer_frag)
{
    monomer_frag.updatePropertyCache(false);
    removeHs(monomer_frag);
    RDKit::MolOps::setAromaticity(monomer_frag);
}

bool alreadyMatched(const RDKit::ROMol& mol, const RDKit::MatchVectType& match)
{
    // Make sure this match hasn't already been accounted for by a previous
    // match
    for (auto [_, id] : match) {
        auto at = mol.getAtomWithIdx(id);
        unsigned int attch;
        if (at->hasProp(MONOMER_IDX) &&
            at->getPropIfPresent(ATTACH_NUM, attch) && attch == NO_ATTACHMENT) {
            return true;
        }
    }
    return false;
}

// Return the atoms in the match, other than the terminal attachment point
// (the R1 of the next monomer, which may be shared), that already belong to a
// monomer.
std::vector<unsigned int>
findOverlappingAtoms(const RDKit::ROMol& mol, const ResidueQuery& query,
                     const RDKit::MatchVectType& match)
{
    std::vector<unsigned int> overlapping_atoms;
    for (const auto& [query_idx, atom_idx] : match) {
        if (query.attch_map[query_idx] != TERMINAL_ATTCHPT &&
            mol.getAtomWithIdx(atom_idx)->hasProp(MONOMER_IDX)) {
            overlapping_atoms.push_back(atom_idx);
        }
    }
    return overlapping_atoms;
}

// Return whether the match, other than its terminal attachment point, includes
// an atom of a rejected overlapping match.
bool hasContestedAtom(const RDKit::ROMol& mol, const ResidueQuery& query,
                      const RDKit::MatchVectType& match)
{
    for (const auto& [query_idx, atom_idx] : match) {
        if (query.attch_map[query_idx] != TERMINAL_ATTCHPT &&
            mol.getAtomWithIdx(atom_idx)->hasProp(CONTESTED)) {
            return true;
        }
    }
    return false;
}

// Remove a monomer, marking its atoms as contested, and renumber the monomers
// after it.
void removeMonomer(
    RDKit::ROMol& mol, std::vector<MonomerMatch>& monomers,
    std::unordered_map<unsigned int, unsigned int>& sidechain_attch_pts,
    unsigned int monomer_idx)
{
    for (auto atom_idx : monomers[monomer_idx].atom_indices) {
        auto atom = mol.getAtomWithIdx(atom_idx);
        atom->clearProp(MONOMER_IDX);
        atom->clearProp(ATTACH_NUM);
        atom->setProp(CONTESTED, true);
    }
    monomers.erase(monomers.begin() + monomer_idx);

    for (auto atom : mol.atoms()) {
        unsigned int idx;
        if (atom->getPropIfPresent(MONOMER_IDX, idx) && idx > monomer_idx) {
            atom->setProp<unsigned int>(MONOMER_IDX, idx - 1);
        }
    }
    std::unordered_map<unsigned int, unsigned int> renumbered_attch_pts;
    for (const auto& [idx, attch_atom_idx] : sidechain_attch_pts) {
        if (idx != monomer_idx) {
            renumbered_attch_pts[idx > monomer_idx ? idx - 1 : idx] =
                attch_atom_idx;
        }
    }
    sidechain_attch_pts = std::move(renumbered_attch_pts);
}

// Add a dummy atom connected to atom_idxs via single bond.
void addDummyAtom(RDKit::RWMol& mol_fragment, unsigned int atom_idx)
{
    static RDKit::Atom dummy_atom(0);

    constexpr bool update_label = false;
    constexpr bool take_ownership = false; // make a copy
    auto new_atom_idx =
        mol_fragment.addAtom(&dummy_atom, update_label, take_ownership);
    mol_fragment.addBond(new_atom_idx, atom_idx, RDKit::Bond::SINGLE);

    // We need to remove an explicit hydrogen, if any, because otherwise the
    // implicit hydrogen/valence calculation can turn sulfur atoms
    // hypervalent, which we don't want: C[SH] -> C[SH2]*, instead of of CS*.
    auto* atom = mol_fragment.getAtomWithIdx(atom_idx);
    if (auto hcount = atom->getNumExplicitHs(); hcount > 0) {
        atom->setNumExplicitHs(hcount - 1);
    }
}

// Add dummy atoms next to the attachment points and remove the terminal
// atom to make a fragment representation of a monomer suitable for search
// in the database.
void decorateFragment(RDKit::RWMol& mol_fragment, const MonomerMatch& monomer,
                      bool with_r1 = true, bool remove_terminal = true)
{
    mol_fragment.beginBatchEdit();
    for (auto* at : mol_fragment.atoms()) {
        auto at_idx = at->getIdx();
        auto ref_idx = at->getProp<unsigned int>(REFERENCE_IDX);
        if (remove_terminal && ref_idx == monomer.terminal_atom) {
            // This is a chain terminating O/N. We need to remove it, since
            // in the enumeration we replace these with dummy atoms
            mol_fragment.removeAtom(at_idx);
        } else if ((with_r1 && ref_idx == monomer.r1) ||
                   (remove_terminal && ref_idx == monomer.r2) ||
                   ref_idx == monomer.r3) {
            addDummyAtom(mol_fragment, at_idx);
        }
    }
    mol_fragment.commitBatchEdit();
    // we only replaced attachment points with dummy atoms, I think
    // we shouldn't require a ring finding or a sanitization,
    // just updating the valence (RDKit now resets them when adding bonds).
    mol_fragment.updatePropertyCache(false);
}

// Search for the mol_fragment in the database. The fragment should have
// dummy atoms next to the attachment points and not have a terminal atom.
std::optional<MonomerID>
findHelmSymbolBySmiles(const RDKit::ROMol& mol_fragment)
{
    const auto& monomers_by_smiles =
        MonomerDatabase::instance().getEnumeratedCoreSmiles();

    auto monomer_smiles = RDKit::MolToSmiles(mol_fragment, true);
    PRINT("  monomer_smiles: {}\n", monomer_smiles);

    if (auto result = monomers_by_smiles.find(monomer_smiles);
        result != monomers_by_smiles.end()) {
        auto& monomer_id = result->second;
        PRINT("  matched symbol: {}\n", monomer_id.symbol);
        return monomer_id;
    }

    PRINT("  no match\n");
    return std::nullopt;
}

std::optional<MonomerLookupResult>
findHelmSymbol(const RDKit::ROMol& mol_fragment,
               MonomerInfoCache& monomer_info_cache,
               bool accept_ambiguous_core = false)
{
    if (auto id = findHelmSymbolBySmiles(mol_fragment)) {
        return MonomerLookupResult{std::move(*id), std::nullopt};
    }

    RDKit::RWMol plain_fragment(mol_fragment);
    // Queue removals so atom indices stay stable during iteration.
    plain_fragment.beginBatchEdit();
    for (const auto* atom : plain_fragment.atoms()) {
        if (atom->getAtomicNum() == 0 && !atom->hasProp(REFERENCE_IDX)) {
            plain_fragment.removeAtom(atom->getIdx());
        }
    }
    plain_fragment.commitBatchEdit();

    auto& database = MonomerDatabase::instance();
    const auto& monomers_by_smiles = database.getEnumeratedCoreRGroupSmiles();
    auto key = coreRGroupLookupKey(plain_fragment);
    if (!key) {
        return std::nullopt;
    }
    auto found = monomers_by_smiles.find(*key);
    if (found == monomers_by_smiles.end()) {
        return std::nullopt;
    }

    prepareMonomerFragmentForCoreMatch(plain_fragment);
    std::optional<MonomerLookupResult> candidate;
    for (const auto& id : found->second) {
        const auto& db_monomer =
            monomer_info_cache.get(id.symbol, id.chain_type);
        auto attachment_atoms =
            matchMonomerDefinition(plain_fragment, db_monomer);
        if (!attachment_atoms) {
            continue;
        }
        MonomerLookupResult match{id, std::move(*attachment_atoms)};
        if (accept_ambiguous_core) {
            return match;
        }
        if (candidate &&
            (!(candidate->id == match.id) ||
             candidate->attachment_atoms != match.attachment_atoms)) {
            return std::nullopt;
        }
        candidate = std::move(match);
    }
    return candidate;
}

std::optional<MonomerLookupResult>
findHelmSymbol(const RDKit::ROMol& atomistic_mol, const MonomerMatch& monomer,
               MonomerInfoCache& monomer_info_cache)
{
    PRINT("findHelmSymbol {}\n", fmt::join(monomer.atom_indices, " "));
    PRINT("  rs: {} {} {} {}\n", monomer.r1, monomer.r2, monomer.r3,
          monomer.terminal_atom);

    for (bool with_r1 : {true, false}) {
        for (bool remove_terminal : {true, false}) {
            auto mol_fragment =
                ExtractMolFragment(atomistic_mol, monomer.atom_indices, false);
            decorateFragment(*mol_fragment, monomer, with_r1, remove_terminal);
            if (auto id = findHelmSymbolBySmiles(*mol_fragment)) {
                std::optional<CoreAttachmentMap> attachment_atoms;
                const auto& info =
                    monomer_info_cache.get(id->symbol, id->chain_type);
                if (info.core_smiles && !info.core_smiles->empty() &&
                    info.rgroups && !info.rgroups->empty() &&
                    *info.rgroups != "\"\"") {
                    auto original_fragment = ExtractMolFragment(
                        atomistic_mol, monomer.atom_indices, false);
                    prepareMonomerFragmentForCoreMatch(*original_fragment);
                    attachment_atoms =
                        matchMonomerDefinition(*original_fragment, info);
                }
                return MonomerLookupResult{std::move(*id),
                                           std::move(attachment_atoms)};
            }
        }
    }

    auto mol_fragment =
        ExtractMolFragment(atomistic_mol, monomer.atom_indices, false);
    return findHelmSymbol(*mol_fragment, monomer_info_cache);
}

std::optional<MonomerLookupResult>
findHelmSymbolWithCachedMiss(const RDKit::ROMol& atomistic_mol,
                             MonomerMatch& monomer,
                             MonomerInfoCache& monomer_info_cache)
{
    if (monomer.failed_lookup_signature &&
        *monomer.failed_lookup_signature ==
            MonomerLookupSignature{monomer.atom_indices, monomer.r1, monomer.r2,
                                   monomer.r3, monomer.terminal_atom}) {
        return std::nullopt;
    }

    auto match = findHelmSymbol(atomistic_mol, monomer, monomer_info_cache);
    if (!match) {
        monomer.failed_lookup_signature =
            MonomerLookupSignature{monomer.atom_indices, monomer.r1, monomer.r2,
                                   monomer.r3, monomer.terminal_atom};
    } else {
        monomer.failed_lookup_signature.reset();
    }
    return match;
}

std::optional<MonomerID>
findMonomerIdForBuild(const RDKit::ROMol& atomistic_mol, MonomerMatch& monomer,
                      MonomerInfoCache& monomer_info_cache)
{
    if (!monomer.database_id) {
        if (auto match = findHelmSymbolWithCachedMiss(atomistic_mol, monomer,
                                                      monomer_info_cache)) {
            monomer.database_id = std::move(match->id);
        }
    }
    return monomer.database_id;
}

/*
 * Function that takes the SMARTS query and atomistic molecule and adds the atom
 * indices of the matches to the monomers vector
 *
 * A match that overlaps an earlier match (e.g. two candidate residues sharing
 * a backbone nitrogen or a beta carbon) throws, which makes toMonomeric() retry
 * in complex mode, or fail. If reject_overlapping is true, all the overlapping
 * matches are rejected instead, leaving their atoms to be grouped with the
 * remaining atoms. As no candidate is preferred, the result doesn't depend on
 * the order of the matches.
 */
void addMatchesToMonomers(
    const ResidueQuery& query, RDKit::ROMol& atomistic_mol,
    std::vector<MonomerMatch>& monomers,
    std::unordered_map<unsigned int, unsigned int>& sidechain_attch_pts,
    bool reject_overlapping)
{
    // Set a final function check that ensures the entire match has not
    // already been accounted for by a previous SMARTS search.
    RDKit::SubstructMatchParameters params;
    params.useChirality = query.use_chirality;
    auto matches = RDKit::SubstructMatch(atomistic_mol, *query.mol, params);

    for (const auto& match : matches) {
        if (alreadyMatched(atomistic_mol, match)) {
            continue;
        }
        auto overlapping_atoms =
            findOverlappingAtoms(atomistic_mol, query, match);
        if (!overlapping_atoms.empty() && !reject_overlapping) {
            throw std::runtime_error(
                fmt::format("Atom {} belongs to more than 1 monomer",
                            overlapping_atoms.front()));
        }
        if (!overlapping_atoms.empty() ||
            hasContestedAtom(atomistic_mol, query, match)) {
            PRINT("reject overlapping match {}: {}\n", query.name,
                  fmt::join(match, " "));
            std::set<unsigned int> overlapping_monomers;
            for (auto atom_idx : overlapping_atoms) {
                overlapping_monomers.insert(
                    atomistic_mol.getAtomWithIdx(atom_idx)
                        ->getProp<unsigned int>(MONOMER_IDX));
            }
            // Remove from the end, so the remaining indices stay valid
            for (auto it = overlapping_monomers.rbegin();
                 it != overlapping_monomers.rend(); ++it) {
                removeMonomer(atomistic_mol, monomers, sidechain_attch_pts,
                              *it);
            }
            for (const auto& [query_idx, atom_idx] : match) {
                if (query.attch_map[query_idx] != TERMINAL_ATTCHPT) {
                    atomistic_mol.getAtomWithIdx(atom_idx)->setProp(CONTESTED,
                                                                    true);
                }
            }
            continue;
        }
        PRINT("match {}: {}\n", query.name, fmt::join(match, " "));
        MonomerMatch monomer;
        auto monomer_idx = monomers.size();
        for (const auto& [query_idx, atom_idx] : match) {
            auto atom = atomistic_mol.getAtomWithIdx(atom_idx);
            auto map_no = query.attch_map[query_idx];

            // Map number TERMINAL_ATTCHPT corresponds to the R1 in the next
            // monomer, so do not add it if it is present *unless* it is an
            // oxygen which implies the end of the PEPTIDE chain without a
            // special capping group.
            if (map_no != TERMINAL_ATTCHPT ||
                (atom->getAtomicNum() == 8 && atom->getDegree() == 1)) {
                atom->setProp<unsigned int>(MONOMER_IDX, monomer_idx);
                monomer.atom_indices.push_back(atom->getIdx());

                // This helps us identify linkages later
                if (map_no != SIDECHAIN_ATTCHPT) {
                    atom->setProp<unsigned int>(ATTACH_NUM, map_no);
                }
            }

            if (map_no != NO_ATTACHMENT) {
                if (map_no == 1) {
                    monomer.r1 = atom->getIdx();
                } else if (map_no == 2) {
                    monomer.r2 = atom->getIdx();
                } else if (map_no == 3) {
                    monomer.r3 = atom->getIdx();
                } else if (map_no == TERMINAL_ATTCHPT) {
                    monomer.terminal_atom = atom->getIdx();
                } else if (map_no == SIDECHAIN_ATTCHPT) {
                    // if there is a side chain, the attachment point will be at
                    // the SIDECHAIN_IDX and will be indicated by the presence
                    // of the atom map number.
                    sidechain_attch_pts[monomer_idx] = atom_idx;
                }
            }
        }
        monomers.push_back(monomer);
    }
}

// Delete the atoms on the far side of the non-ring bond between near_atom_idx
// and far_atom_idx.
void deleteFarAtoms(RDKit::RWMol& mol, int near_atom_idx, int far_atom_idx)
{
    std::vector<bool> visited(mol.getNumAtoms(), false);
    visited[near_atom_idx] = true;

    std::function<void(size_t)> dfs = [&](size_t atom_idx) {
        visited[atom_idx] = true;
        auto atom = mol.getAtomWithIdx(atom_idx);
        for (const auto& nbr : mol.atomNeighbors(atom)) {
            auto nbr_idx = nbr->getIdx();
            if (!visited[nbr_idx]) {
                dfs(nbr->getIdx());
            }
        }
        mol.removeAtom(atom);
    };

    mol.beginBatchEdit();
    dfs(far_atom_idx);
    mol.commitBatchEdit();
};

// Return a bitset of bonds where the bonds matching the query are on.
// The query must match two atoms.
std::vector<bool> getBondMatches(RDKit::ROMol& mol, RDKit::ROMol& bond_query)
{
    assert(bond_query.getNumAtoms() == 2);
    std::vector<bool> bond_matches(mol.getNumBonds());
    for (const auto& match : RDKit::SubstructMatch(mol, bond_query)) {
        auto* bond = mol.getBondBetweenAtoms(match[0].second, match[1].second);
        bond_matches[bond->getIdx()] = true;
    }
    return bond_matches;
}

// Take the atoms in candidate atoms, which constitute the linked sidechains
// between two monomers, and determine which atoms belong to each monomer.
// The ideal partition  results in at least one of the resulting monomers being
// found in the monomer database; if none are found, heuristics will be used
// such as preferring bonds between heteroatoms.
void partitionLinkingSidechain(const RDKit::ROMol& atomistic_mol,
                               std::vector<MonomerMatch>& monomers,
                               const std::vector<unsigned int>& candidate_atoms,
                               unsigned int attch_at_idx1,
                               unsigned int attch_at_idx2,
                               MonomerInfoCache& monomer_info_cache)
{
    // This represents a possible cut point to use when we don't find any
    // matches in the monomer database.
    struct CutCandidate {
        // "Test mols" contain _only_ the atoms belonging to a monomer if we go
        // with this cut (plus dummies at attachment points)
        std::shared_ptr<RDKit::ROMol> test_mol1;
        std::shared_ptr<RDKit::ROMol> test_mol2;

        // These atoms indices are used with the "fragment mols" which include
        // the corresponding monomer plus _all_ atoms in the path between the
        // two monomers. We used this because the path was determined using
        // these fragments and using yet another atom mapping would be even
        // more confusing. :-)
        int near_atom_idx1;
        int near_atom_idx2;

        // The lower the better.
        int score;
    };

    // Extract a fragment containing the monomer backbone plus the entire
    // linker leading to the other monomer. The fragment is decorated
    // to be suitable for querying findHelmSymbol.
    auto make_fragment = [&](MonomerMatch& monomer) {
        auto atom_indices = monomer.atom_indices; // copy
        atom_indices.insert(atom_indices.end(), candidate_atoms.begin(),
                            candidate_atoms.end());
        atom_indices.push_back(attch_at_idx1);
        atom_indices.push_back(attch_at_idx2);
        auto mol_fragment =
            ExtractMolFragment(atomistic_mol, atom_indices, false);
        decorateFragment(*mol_fragment, monomer);
        RDKit::MolOps::findSSSR(*mol_fragment);
        std::unordered_map<unsigned int, unsigned int> atom_map;
        for (auto* frag_atom : mol_fragment->atoms()) {
            unsigned int ref_idx = 0;
            if (frag_atom->getPropIfPresent(REFERENCE_IDX, ref_idx)) {
                atom_map[ref_idx] = frag_atom->getIdx();
                PRINT(" {} -> {}\n", ref_idx, frag_atom->getIdx());
            }
        }
        std::list<int> path_list = RDKit::MolOps::getShortestPath(
            *mol_fragment, atom_map[attch_at_idx1], atom_map[attch_at_idx2]);
        std::vector<int> path(path_list.begin(), path_list.end());
        PRINT("path({}, {}): {}\n", atom_map[attch_at_idx1],
              atom_map[attch_at_idx2], fmt::join(path, " "));
        return std::make_pair(mol_fragment, path);
    };

    // A "test mol" is a copy of the given fragment where all the atoms on the
    // far side of the specified bond have been deleted and replaced with one
    // dummy atom. Used for querying findHelmSymbol().
    auto make_test_mol = [&](const RDKit::RWMol& mol_fragment,
                             auto near_atom_idx, auto far_atom_idx) {
        auto test_mol = std::make_shared<RDKit::RWMol>(mol_fragment); // copy
        addDummyAtom(*test_mol, near_atom_idx);
        deleteFarAtoms(*test_mol, near_atom_idx, far_atom_idx);
        return test_mol;
    };

    // Update the R3 attachment point in monomers[monomer_idx] as well as the
    // necessary atom properties in atomistic_mol.
    auto update_monomer = [&](unsigned int monomer_idx,
                              const RDKit::ROMol& mol_fragment,
                              const RDKit::ROMol& test_mol,
                              unsigned int r3_atom_idx) {
        auto* r3_atom = mol_fragment.getAtomWithIdx(r3_atom_idx);
        auto ref_r3_atom_idx = r3_atom->getProp<unsigned int>(REFERENCE_IDX);
        auto* ref_r3_atom = atomistic_mol.getAtomWithIdx(ref_r3_atom_idx);
        ref_r3_atom->setProp<unsigned int>(ATTACH_NUM, 3);
        auto& monomer = monomers[monomer_idx];
        monomer.r3 = ref_r3_atom_idx;
        const bool keep_terminal_atom =
            std::ranges::find(monomer.atom_indices, monomer.terminal_atom) !=
            monomer.atom_indices.end();
        monomer.atom_indices.clear();
        if (keep_terminal_atom) {
            monomer.atom_indices.push_back(monomer.terminal_atom);
        }
        for (auto* atom : test_mol.atoms()) {
            if (unsigned int ref_idx = 0;
                atom->getPropIfPresent(REFERENCE_IDX, ref_idx)) {
                auto* ref_atom = atomistic_mol.getAtomWithIdx(ref_idx);
                ref_atom->setProp<unsigned int>(MONOMER_IDX, monomer_idx);
                monomer.atom_indices.push_back(ref_idx);
            }
        }
        PRINT("update_monomer {}: {}\n", monomer_idx,
              fmt::join(monomer.atom_indices, " "));
    };

    // Compute a score for cutting the bond between the specified atoms.
    // Zero means "no"; the lower, the better.
    auto score_cut = [&](const RDKit::ROMol& mol_fragment, int at_idx1,
                         int at_idx2, const std::vector<bool>& disulfide_bonds,
                         const std::vector<bool>& amide_or_ester_bonds) {
        auto* bond = mol_fragment.getBondBetweenAtoms(at_idx1, at_idx2);
        auto bond_idx = bond->getIdx();
        if (disulfide_bonds[bond_idx]) {
            return -2;
        } else if (amide_or_ester_bonds[bond_idx]) {
            return -1;
        } else {
            return 0;
        }
    };

    // Fallback for linkers that are not in the database, such as a staple
    // that connects two side chains. Cut the path in two places: each side
    // keeps as much of the path as still gives a standard amino acid, and
    // everything in between becomes a new monomer. Returns false if no such
    // pair of cuts exists.
    auto partition_with_linker = [&](const RDKit::RWMol& fragment1,
                                     const std::vector<int>& path1,
                                     const RDKit::RWMol& fragment2,
                                     const std::vector<int>& path2,
                                     unsigned int monomer_idx1,
                                     unsigned int monomer_idx2) {
        static const std::string_view standard_symbols{"ACDEFGHIKLMNPQRSTVWY"};
        // Is the monomer left after cutting at this bond, with hydrogen in
        // place of the far side, a standard amino acid?
        auto is_standard_amino_acid = [&](const RDKit::ROMol& fragment,
                                          int near_atom_idx, int far_atom_idx) {
            RDKit::RWMol probe(fragment);
            deleteFarAtoms(probe, near_atom_idx, far_atom_idx);
            probe.updatePropertyCache(false);
            auto id = findHelmSymbolBySmiles(probe);
            return id && id->chain_type == ChainType::PEPTIDE &&
                   id->symbol.size() == 1 &&
                   standard_symbols.find(id->symbol) != std::string_view::npos;
        };

        auto* ring_info = fragment1.getRingInfo();
        // Bond i joins path[i] and path[i + 1]; find the farthest bond
        // from each end at which a standard amino acid is left.
        std::optional<size_t> cut1;
        std::optional<size_t> cut2;
        for (size_t i = 0; i + 1 < path1.size(); i++) {
            auto* bond = fragment1.getBondBetweenAtoms(path1[i], path1[i + 1]);
            if (ring_info->numBondRings(bond->getIdx()) != 0) {
                continue;
            }
            // The bond order is not stored in the link between monomers, so a
            // double or triple bond would become a single bond on a roundtrip.
            if (bond->getBondType() != RDKit::Bond::SINGLE) {
                continue;
            }
            if (is_standard_amino_acid(fragment1, path1[i], path1[i + 1])) {
                cut1 = i;
            }
            // Monomer 2 grows towards lower path indices, so keep the first.
            if (!cut2 &&
                is_standard_amino_acid(fragment2, path2[i + 1], path2[i])) {
                cut2 = i;
            }
        }
        // The linker must have at least two atoms, one for each attachment.
        if (!cut1 || !cut2 || *cut2 < *cut1 + 2) {
            return false;
        }
        PRINT("linker cuts {}-{} and {}-{}\n", path1[*cut1], path1[*cut1 + 1],
              path2[*cut2 + 1], path2[*cut2]);

        auto test_mol1 =
            make_test_mol(fragment1, path1[*cut1], path1[*cut1 + 1]);
        auto test_mol2 =
            make_test_mol(fragment2, path2[*cut2 + 1], path2[*cut2]);
        auto ref_idx_of = [](const RDKit::ROMol& frag, int atom_idx) {
            return frag.getAtomWithIdx(atom_idx)->getProp<unsigned int>(
                REFERENCE_IDX);
        };
        auto linker_r1 = ref_idx_of(fragment1, path1[*cut1 + 1]);
        auto linker_r2 = ref_idx_of(fragment2, path2[*cut2]);
        // Which monomer is processed first depends on the iteration order of
        // an unordered container, so connect R1 to the lower monomer index to
        // make the result the same on every platform.
        if (monomer_idx1 > monomer_idx2) {
            std::swap(linker_r1, linker_r2);
        }

        update_monomer(monomer_idx1, fragment1, *test_mol1, path1[*cut1]);
        update_monomer(monomer_idx2, fragment2, *test_mol2, path2[*cut2 + 1]);

        MonomerMatch linker;
        linker.r1 = linker_r1;
        linker.r2 = linker_r2;
        auto linker_idx = static_cast<unsigned int>(monomers.size());
        for (auto at_idx : candidate_atoms) {
            auto* atom = atomistic_mol.getAtomWithIdx(at_idx);
            if (!atom->hasProp(MONOMER_IDX)) {
                atom->setProp<unsigned int>(MONOMER_IDX, linker_idx);
                linker.atom_indices.push_back(at_idx);
            }
        }
        atomistic_mol.getAtomWithIdx(linker_r1)->setProp<unsigned int>(
            ATTACH_NUM, 1);
        atomistic_mol.getAtomWithIdx(linker_r2)->setProp<unsigned int>(
            ATTACH_NUM, 2);
        monomers.push_back(std::move(linker));
        PRINT("linker monomer {}: {}\n", linker_idx,
              fmt::join(monomers.back().atom_indices, " "));
        return true;
    };

    // ---- Main body of function ----

    PRINT("\npartitionLinkingSidechain\n");

    auto monomer_idx1 = atomistic_mol.getAtomWithIdx(attch_at_idx1)
                            ->getProp<unsigned int>(MONOMER_IDX);
    auto monomer_idx2 = atomistic_mol.getAtomWithIdx(attch_at_idx2)
                            ->getProp<unsigned int>(MONOMER_IDX);
    PRINT("monomer before {}: {}\n", monomer_idx1,
          fmt::join(monomers[monomer_idx1].atom_indices, " "));
    PRINT("monomer before {}: {}\n", monomer_idx2,
          fmt::join(monomers[monomer_idx2].atom_indices, " "));
    auto [fragment1, path1] = make_fragment(monomers[monomer_idx1]);
    auto [fragment2, path2] = make_fragment(monomers[monomer_idx2]);
    auto* ring_info = fragment1->getRingInfo();

    static const std::unique_ptr<RDKit::ROMol> amide_or_ester_query(
        RDKit::SmartsToMol("[$(C=O)][N,O]"));
    static const std::unique_ptr<RDKit::ROMol> disulfide_query(
        RDKit::SmartsToMol("SS"));
    auto amide_or_ester_bonds =
        getBondMatches(*fragment1, *amide_or_ester_query);
    auto disulfide_bonds = getBondMatches(*fragment1, *disulfide_query);

    std::vector<CutCandidate> cut_candidates;
    // Loop back through the paths, searching for the cut point.
    for (size_t i = 0; i < path1.size() - 1; i++) {
        auto near_atom_idx1 = path1[i];
        auto far_atom_idx1 = path1[i + 1];
        auto near_atom_idx2 = path2[i + 1];
        auto far_atom_idx2 = path2[i];
        auto* bond =
            fragment1->getBondBetweenAtoms(near_atom_idx1, far_atom_idx1);
        if (ring_info->numBondRings(bond->getIdx()) != 0) {
            // A ring bond wouldn't cut the link between monomers, so skip it.
            continue;
        }

        auto test_mol1 =
            make_test_mol(*fragment1, near_atom_idx1, far_atom_idx1);
        auto test_mol2 =
            make_test_mol(*fragment2, near_atom_idx2, far_atom_idx2);

        if (findHelmSymbol(*test_mol1, monomer_info_cache, true) ||
            findHelmSymbol(*test_mol2, monomer_info_cache, true)) {
            // Found a cut!
            PRINT("found a cut1 {}-{}\n", near_atom_idx1, far_atom_idx1);

            update_monomer(monomer_idx1, *fragment1, *test_mol1,
                           near_atom_idx1);
            update_monomer(monomer_idx2, *fragment2, *test_mol2,
                           near_atom_idx2);
            PRINT("done with partition\n");
            return;
        } else {
            auto score = score_cut(*fragment1, near_atom_idx1, far_atom_idx1,
                                   disulfide_bonds, amide_or_ester_bonds);
            PRINT("Candidate {}-{} score {}\n", near_atom_idx1, far_atom_idx1,
                  score);
            if (score != 0) {
                cut_candidates.push_back({test_mol1, test_mol2, near_atom_idx1,
                                          near_atom_idx2, score});
            }
        }
    }

    // No cuts matched any known monomers; see if we have a good fallback
    // candidate from the bond SMARTS searches.
    std::ranges::sort(cut_candidates, {}, &CutCandidate::score);
    if (cut_candidates.empty() ||
        (cut_candidates.size() > 1 &&
         cut_candidates[0].score == cut_candidates[1].score)) {
        if (!partition_with_linker(*fragment1, path1, *fragment2, path2,
                                   monomer_idx1, monomer_idx2)) {
            throw std::runtime_error("Couldn't find partition");
        }
        return;
    }
    auto& cut = cut_candidates.front();
    update_monomer(monomer_idx1, *fragment1, *cut.test_mol1,
                   cut.near_atom_idx1);
    update_monomer(monomer_idx2, *fragment2, *cut.test_mol2,
                   cut.near_atom_idx2);
}

// Return the list of side chain atoms reachable from attch_at_idx. If the
// sidechain reaches another monomer via a non-attachment atom, the other
// monomer's attachment value is returned in the second value. In that case the
// list will presumably contain atoms from both monomers, which need to be
// partitioned.
std::pair<std::vector<unsigned int>, std::optional<unsigned int>>
getSidechainAtoms(const RDKit::ROMol& atomistic_mol, unsigned int monomer_idx,
                  unsigned int attch_at_idx)
{
    std::vector<bool> is_visited(atomistic_mol.getNumAtoms(), false);
    std::vector<unsigned int> visited_atoms;
    std::optional<unsigned int> other_attach_at_idx;

    std::queue<unsigned int> q;
    q.push(attch_at_idx);
    is_visited[attch_at_idx] = true;

    // BFS search for reachable atoms that are assiged to any monomer yet.
    while (!q.empty()) {
        auto at_idx = q.front();
        q.pop();
        auto at = atomistic_mol.getAtomWithIdx(at_idx);

        // Track atoms without MONOMER_IDX that we visited
        if (!at->hasProp(MONOMER_IDX) && at_idx != attch_at_idx) {
            visited_atoms.push_back(at_idx);
        }

        // Continue BFS to neighbors
        for (const auto& nbr : atomistic_mol.atomNeighbors(at)) {
            auto nbr_idx = nbr->getIdx();

            if (is_visited[nbr_idx]) {
                continue;
            }

            if (unsigned int nbr_monomer_idx = 0;
                nbr->getPropIfPresent(MONOMER_IDX, nbr_monomer_idx)) {
                if (nbr_monomer_idx != monomer_idx &&
                    !nbr->hasProp(ATTACH_NUM)) {
                    if (other_attach_at_idx) {
                        throw std::runtime_error(
                            // Technically it could be the same atom twice if
                            // the attachment atom is in a ring, but I haven't
                            // seen cases like that.
                            fmt::format(
                                "Side chain starting from {} reaches "
                                "more than one atom in a different monomer",
                                attch_at_idx));
                    }
                    other_attach_at_idx = nbr_idx;
                } else {
                    // Don't traverse atoms that already have MONOMER_IDX
                    // unless it's the attachment atom (beta carbon), because
                    // there could be branching there and we still want to
                    // capture that branch.
                    continue;
                }
            }

            is_visited[nbr_idx] = true;
            q.push(nbr_idx);
        }
    }
    return std::make_pair(std::move(visited_atoms), other_attach_at_idx);
}

void addSidechainToMonomer(const RDKit::ROMol& atomistic_mol,
                           std::vector<MonomerMatch>& monomers,
                           unsigned int monomer_idx, unsigned int attch_at_idx,
                           MonomerInfoCache& monomer_info_cache)
{
    auto [visited_atoms, attch_at_idx2] =
        getSidechainAtoms(atomistic_mol, monomer_idx, attch_at_idx);

    PRINT("addSidechainToMonomer visited_atoms: {}\n",
          fmt::join(visited_atoms, " "));

    if (!attch_at_idx2) {
        // Non-linking side chain; assign atoms to monomer.
        auto& monomer = monomers[monomer_idx];
        for (auto at_idx : visited_atoms) {
            auto at = atomistic_mol.getAtomWithIdx(at_idx);
            at->setProp<unsigned int>(MONOMER_IDX, monomer_idx);
            monomer.atom_indices.push_back(at_idx);
        }
    } else {
        // We reached another monomer, so we need to figure out where our
        // sidechain actually ends and the other one begins. This call sets the
        // atom properties for both monomers' sidechains.
        partitionLinkingSidechain(atomistic_mol, monomers, visited_atoms,
                                  attch_at_idx, *attch_at_idx2,
                                  monomer_info_cache);
    }
}

int countAttachments(const MonomerMatch& monomer)
{
    return (monomer.r1 != NO_ATTACHMENT) + (monomer.r2 != NO_ATTACHMENT) +
           (monomer.r3 != NO_ATTACHMENT);
}

// Find a neighbor of atom_idx that is already in an assigned monomer.
unsigned int findNeighbor(const RDKit::ROMol& atomistic_mol,
                          const unsigned int atom_idx)
{
    auto at = atomistic_mol.getAtomWithIdx(atom_idx);
    for (const auto& nbr : atomistic_mol.atomNeighbors(at)) {
        if (nbr->hasProp(MONOMER_IDX)) {
            return nbr->getIdx();
        }
    }
    throw std::runtime_error(
        fmt::format("Couldn't find neighbor of atom {}", atom_idx));
}

// Find the atom to which a terminal monomer is connected.
unsigned int findNeighbor(const RDKit::ROMol& atomistic_mol,
                          const MonomerMatch& monomer)
{
    auto at_idx = monomer.r1 != NO_ATTACHMENT   ? monomer.r1
                  : monomer.r2 != NO_ATTACHMENT ? monomer.r2
                  : monomer.r3 != NO_ATTACHMENT ? monomer.r3
                                                : NO_ATTACHMENT;
    if (at_idx == NO_ATTACHMENT) {
        auto msg = fmt::format("Monomer has no neighbor: ",
                               fmt::join(monomer.atom_indices, " "));
        throw std::runtime_error(msg);
    }
    return findNeighbor(atomistic_mol, at_idx);
}

std::optional<unsigned int>
getNeighboringMonomerIdx(const RDKit::ROMol& atomistic_mol,
                         unsigned int atom_idx)
{
    if (atom_idx == NO_ATTACHMENT) {
        return {};
    }
    auto nei_idx = findNeighbor(atomistic_mol, atom_idx);
    auto* atom = atomistic_mol.getAtomWithIdx(nei_idx);
    if (unsigned int monomer_idx = 0;
        atom->getPropIfPresent(MONOMER_IDX, monomer_idx)) {
        return monomer_idx;
    }
    return {};
}

// A funky ring happens when the R1 and R2 attachment points from one monomer
// are connected to the same monomer.
bool formsFunkyRing(const RDKit::ROMol& atomistic_mol,
                    const MonomerMatch& monomer)
{
    auto m1 = getNeighboringMonomerIdx(atomistic_mol, monomer.r1);
    auto m2 = getNeighboringMonomerIdx(atomistic_mol, monomer.r2);
    return monomer.r2prime != NO_ATTACHMENT || (m1 && m2 && *m1 == *m2);
}

// Consider merging one or all of terminal_monomers onto the monomer that is
// connected to them via atom_idx. If merging is done, both monomers and
// terminal_monomers are modified, with terminal_monomers containing only the
// one(s) that were not merged. The atom properties of atomistic_mol are
// modified, too.
//
// Monomers can be merged for three reasons: 1) to avoid branching on the
// backbone, for example in situations where an amino acid nitrogen has more
// than one substituent, as in N,N-diethyl glycine; 2) to select a more
// specific entry from the monomer database; for example, if there is an
// N-methyl glycine in the database, use that instead of an ad-hoc {[[C:2]].G};
// 3) for "ring joints", where one monomer is connected to the N of the next
// monomer by more than one bond.
void considerMerge(const RDKit::ROMol& atomistic_mol,
                   std::vector<MonomerMatch>& monomers, unsigned int atom_idx,
                   std::vector<MonomerMatch>& terminal_monomers,
                   MonomerInfoCache& monomer_info_cache)
{
    assert(!terminal_monomers.empty());

    PRINT("considerMerge on atom {}: {} terminal candidates\n", atom_idx,
          terminal_monomers.size());

    auto* atom = atomistic_mol.getAtomWithIdx(atom_idx);
    auto monomer_idx = atom->getProp<unsigned int>(MONOMER_IDX);
    auto& monomer = monomers[monomer_idx];

    // Is atom_idx next to a different, already tagged monomer?
    auto has_neighbor_in_another_monomer = [&]() {
        for (const auto& nbr : atomistic_mol.atomNeighbors(atom)) {
            unsigned int nbr_monomer_idx = 0;
            if (nbr->getPropIfPresent(MONOMER_IDX, nbr_monomer_idx) &&
                nbr_monomer_idx != monomer_idx) {
                return true;
            }
        }
        return false;
    };

    // Determine whether the atom identified by at_idx no longer qualifies as
    // an attachment point. This happens when after merging in a candidate
    // monomer means that the atom can't connect to other monomers anymore.
    // Returns at_idx if the atoms still qualifies; otherwise NO_ATTACHMENT.
    auto maybe_clear_r = [&](auto at_idx) {
        if (at_idx == atom_idx) {
            // TODO: Do we need to handle graph hydrogens too?
            auto hcount = atom->getTotalNumHs();
            if (hcount == 0 && !has_neighbor_in_another_monomer()) {
                return NO_ATTACHMENT;
            }
        }
        return at_idx;
    };

    // Update the attachment points as needed to ensure that findHelmSymbol
    // can match the monomer properly.
    auto fix_query_monomer = [&](auto& merged_monomer) {
        if (terminal_monomers.size() > 1 ||
            formsFunkyRing(atomistic_mol, terminal_monomers[0])) {
            merged_monomer.r1 = maybe_clear_r(merged_monomer.r1);
        }
        if (atom_idx == merged_monomer.r2) {
            merged_monomer.terminal_atom = NO_ATTACHMENT;
        }
        merged_monomer.r2 = maybe_clear_r(merged_monomer.r2);
    };

    // Update the MONOMER_IDX and ATTACH_NUM atoms properties in atomistic_mol
    // to reflect the the merged_monomer and overwrite monomer with the latter.
    auto accept_merge = [&](auto& merged_monomer) {
        monomer = std::move(merged_monomer);
        for (auto idx : monomer.atom_indices) {
            auto at = atomistic_mol.getAtomWithIdx(idx);
            at->setProp<unsigned int>(MONOMER_IDX, monomer_idx);
            if (idx == monomer.r1) {
                at->setProp<unsigned int>(ATTACH_NUM, 1);
            } else if (idx == monomer.r2) {
                at->setProp<unsigned int>(ATTACH_NUM, 2);
            } else if (idx == monomer.r3) {
                at->setProp<unsigned int>(ATTACH_NUM, 3);
            } else {
                at->clearProp(ATTACH_NUM);
            }
        }
    };

    // Does merging all of the candidates match a known monomer?
    auto monomer_merge_all = monomer; // copy
    for (auto& candidate : terminal_monomers) {
        monomer_merge_all.atom_indices.insert(
            monomer_merge_all.atom_indices.end(),
            candidate.atom_indices.begin(), candidate.atom_indices.end());
    }
    fix_query_monomer(monomer_merge_all);
    if (findHelmSymbol(atomistic_mol, monomer_merge_all, monomer_info_cache)) {
        accept_merge(monomer_merge_all);
        terminal_monomers.clear();
        PRINT("merged all due to symbol match: {}\n",
              fmt::join(monomer.atom_indices, " "));
        return;
    }

    if (terminal_monomers.size() > 1) {
        // Does merging one of the candidates match a known monomer?
        for (auto candidate = terminal_monomers.begin();
             candidate != terminal_monomers.end(); candidate++) {
            auto monomer_merge_one = monomer; // copy
            monomer_merge_one.atom_indices.insert(
                monomer_merge_one.atom_indices.end(),
                candidate->atom_indices.begin(), candidate->atom_indices.end());
            if (findHelmSymbol(atomistic_mol, monomer_merge_one,
                               monomer_info_cache)) {
                accept_merge(monomer_merge_one);
                terminal_monomers.erase(candidate);
                PRINT("merged one due to symbol match: {}\n",
                      fmt::join(monomer.atom_indices, " "));
                return;
            }
        }

        // Merge all even though it has no symbol, because we can't have
        // branching on the backbone.
        accept_merge(monomer_merge_all);
        terminal_monomers.clear();
        PRINT("merged all to avoid branching: {}\n",
              fmt::join(monomer.atom_indices, " "));
        return;
    }

    // If we got here, we only have one candidate, and merging it does not
    // match a known monomer. Merge if the reference atom has a neighbor in a
    // different, non-terminal monomer, because we can't have branching on the
    // backbone. We also must merge if the connection with the candidate forms
    // a ring, because the can only be one bond between monomers.
    auto& candidate = terminal_monomers[0];
    if (has_neighbor_in_another_monomer() ||
        formsFunkyRing(atomistic_mol, candidate)) {
        auto monomer_merge_one = monomer; // copy
        monomer_merge_one.atom_indices.insert(
            monomer_merge_one.atom_indices.end(),
            candidate.atom_indices.begin(), candidate.atom_indices.end());
        accept_merge(monomer_merge_one);
        terminal_monomers.clear();
        PRINT("merged one to avoid branching: {}\n",
              fmt::join(monomer.atom_indices, " "));
        return;
    }

    PRINT("merged none\n");
}

void groupRemainingAtoms(const RDKit::ROMol& atomistic_mol,
                         std::vector<MonomerMatch>& monomers,
                         MonomerInfoCache& monomer_info_cache)
{
    /*
     * Group all remaining atoms into their own monomers by connectivity.
     *
     * This is done by performing a BFS search starting from each atom that
     * does not belong to a monomer, determined by the presence of the
     * MONOMER_IDX property.
     */
    std::vector<bool> visited(atomistic_mol.getNumAtoms(), false);
    std::unordered_map<unsigned int, std::vector<MonomerMatch>>
        terminal_monomers;
    for (unsigned int i = 0; i < atomistic_mol.getNumAtoms(); ++i) {
        auto at = atomistic_mol.getAtomWithIdx(i);
        if (at->hasProp(MONOMER_IDX)) {
            continue;
        }

        MonomerMatch monomer;
        std::queue<unsigned int> q;
        q.push(i);
        while (!q.empty()) {
            auto at_idx = q.front();
            q.pop();
            auto at = atomistic_mol.getAtomWithIdx(at_idx);
            if (!visited[at_idx]) {
                visited[at_idx] = true;
                monomer.atom_indices.push_back(at_idx);
                for (const auto& nbr : atomistic_mol.atomNeighbors(at)) {
                    if (visited[nbr->getIdx()]) {
                        continue;
                    }
                    if (!nbr->hasProp(MONOMER_IDX)) {
                        q.push(nbr->getIdx());
                    } else {
                        // Deduce attachment point from attachment point on
                        // neighboring monomer, if there.
                        unsigned int neighbor_attach_num = NO_ATTACHMENT;
                        if (nbr->getPropIfPresent(ATTACH_NUM,
                                                  neighbor_attach_num)) {
                            if (neighbor_attach_num == 1) {
                                // Assume this is a backbone linkage; this could
                                // also be an instance where the neighbor is a
                                // sidechain, but that must be deduced after
                                // ordering monomers
                                if (monomer.r2 == NO_ATTACHMENT) {
                                    monomer.r2 = at_idx;
                                } else {
                                    monomer.r2prime = at_idx;
                                }
                                at->setProp<unsigned int>(ATTACH_NUM, 2);
                            } else if (neighbor_attach_num == 2) {
                                // This is a backbone linkage
                                monomer.r1 = at_idx;
                                at->setProp<unsigned int>(ATTACH_NUM, 1);
                            } else if (neighbor_attach_num == 3) {
                                // Assume this is an R3-R3 linkage; this could
                                // also be an instance where this monomer is a
                                // sidechain, but that must be deduced after
                                // ordering monomers
                                monomer.r3 = at_idx;
                                at->setProp<unsigned int>(ATTACH_NUM, 3);
                            }
                        }
                    }
                }
            }
        }

        if (monomer.atom_indices.empty()) {
            continue;
        }

        if (monomer.atom_indices.size() == 1) {
            // Unless this is attached to an actual attachment point, we should
            // just add this atom to the monomer it is attached to.
            auto at = atomistic_mol.getAtomWithIdx(monomer.atom_indices[0]);
            if (at->getDegree() == 1) {
                auto neigh = *atomistic_mol.atomNeighbors(at).begin();
                unsigned int neigh_attach_num = 0;
                if (neigh->getPropIfPresent(ATTACH_NUM, neigh_attach_num) &&
                    neigh_attach_num == NO_ATTACHMENT) {
                    auto neigh_monomer_idx =
                        neigh->getProp<unsigned int>(MONOMER_IDX);
                    monomers[neigh_monomer_idx].atom_indices.push_back(
                        monomer.atom_indices[0]);
                    at->setProp<unsigned int>(MONOMER_IDX, neigh_monomer_idx);
                    continue;
                }
            }
        }

        if (countAttachments(monomer) == 1 ||
            formsFunkyRing(atomistic_mol, monomer)) {
            // Terminal monomers are a special case: they may need to be
            // merged into their neighbor.
            PRINT("terminal nonmatching monomer: {}\n",
                  fmt::join(monomer.atom_indices, " "));
            PRINT("  rs: {} {} {} {} {}\n", monomer.r1, monomer.r2, monomer.r3,
                  monomer.terminal_atom, monomer.r2prime);
            auto neigh_atom_idx = findNeighbor(atomistic_mol, monomer);
            terminal_monomers[neigh_atom_idx].push_back(monomer);
        } else {
            // set MONOMER_IDX for all atoms in the monomer
            for (auto idx : monomer.atom_indices) {
                atomistic_mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                    MONOMER_IDX, monomers.size());
            }
            PRINT("non-terminal nonmatching monomer: {}\n",
                  fmt::join(monomer.atom_indices, " "));
            PRINT("  rs: {} {} {} {} {}\n", monomer.r1, monomer.r2, monomer.r3,
                  monomer.terminal_atom, monomer.r2prime);
            monomers.push_back(monomer);
        }
    }

    // Process terminal monomers...
    for (auto& [atom_idx, candidate_monomers] : terminal_monomers) {
        considerMerge(atomistic_mol, monomers, atom_idx, candidate_monomers,
                      monomer_info_cache);

        // Add any unmerged terminal monomers to the list.
        for (auto& candidate : candidate_monomers) {
            for (auto idx : candidate.atom_indices) {
                atomistic_mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                    MONOMER_IDX, monomers.size());
            }
            monomers.push_back(candidate);
        }
    }
}

// Make sure that R2-R1 linkages go before other linkages such as R3-R3,
// because the bonds need to be added in that order.
void sortLinkages(std::vector<Linkage>& linkages)
{
    std::ranges::sort(linkages, [](auto& a, auto& b) {
        auto a_is_21 = a.attach_from == 2 && a.attach_to == 1;
        auto b_is_21 = b.attach_from == 2 && b.attach_to == 1;
        return a_is_21 > b_is_21;
    });
}

void detectLinkages(const RDKit::ROMol& atomistic_mol,
                    std::vector<MonomerMatch>& monomers,
                    std::vector<Linkage>& linkages)
{
    // go through bonds, find bonds that are between different monomers,
    // and add them as linkages
    for (const auto& bond : atomistic_mol.bonds()) {
        auto at1 = bond->getBeginAtom();
        auto at2 = bond->getEndAtom();
        unsigned int monomer_idx1 = 0, monomer_idx2 = 0;
        if (at1->getPropIfPresent(MONOMER_IDX, monomer_idx1) &&
            at2->getPropIfPresent(MONOMER_IDX, monomer_idx2) &&
            monomer_idx1 != monomer_idx2) {
            unsigned int attach_num1 = NO_ATTACHMENT;
            unsigned int attach_num2 = NO_ATTACHMENT;
            at1->getPropIfPresent(ATTACH_NUM, attach_num1);
            at2->getPropIfPresent(ATTACH_NUM, attach_num2);

            if (attach_num1 == NO_ATTACHMENT && attach_num2 == NO_ATTACHMENT) {
                // This means we have two monomers that are connected and
                // the attachment point location cannot be determined from
                // both monomers. Since we cannot determine where one
                // monomer starts and the other ends, throw an error.
                throw std::runtime_error(fmt::format(
                    "Atoms {} and {} are bonded and in different monomers but "
                    "attachment points cannot be determined",
                    at1->getIdx(), at2->getIdx()));
            }

            // If no attachment point is present, we assume it
            // is R3 and store it for future reference
            if (attach_num1 == NO_ATTACHMENT) {
                attach_num1 = 3;
                monomers[monomer_idx1].r3 = at1->getIdx();
                at1->setProp<unsigned int>(ATTACH_NUM, attach_num1);
            }
            if (attach_num2 == NO_ATTACHMENT) {
                attach_num2 = 3;
                monomers[monomer_idx2].r3 = at2->getIdx();
                at2->setProp<unsigned int>(ATTACH_NUM, attach_num2);
            }

            if (attach_num2 > attach_num1) {
                // Ensure directionality of the linkage, R2-R1 or R3-R1
                linkages.emplace_back(monomer_idx2, monomer_idx1, attach_num2,
                                      attach_num1);
            } else {
                if (attach_num1 == attach_num2 && attach_num1 < 3) {
                    throw std::runtime_error(fmt::format(
                        "Monomers {} and {} are connected with "
                        "the same attachment point {}, something is wrong",
                        monomer_idx1, monomer_idx2, attach_num1));
                }
                linkages.emplace_back(monomer_idx1, monomer_idx2, attach_num1,
                                      attach_num2);
            }
        }
    }
    sortLinkages(linkages);
}

/*
 * Throw if a backbone attachment point (R1 or R2) of a monomer is used by more
 * than one linkage. This usually means that a larger monomer was split up by
 * the generic amino acid queries; for example, an imide nitrogen between two
 * carbonyls may be identified as an [am] cap with two R1 connections.
 */
void checkBackboneAttachmentPointsUsedOnce(const std::vector<Linkage>& linkages)
{
    std::set<std::pair<unsigned int, unsigned int>> used; // monomer, attchpt
    auto check = [&](unsigned int monomer_idx, unsigned int attchpt) {
        if (attchpt != 1 && attchpt != 2) {
            return;
        }
        if (!used.insert({monomer_idx, attchpt}).second) {
            throw std::runtime_error(
                fmt::format("Attachment point R{} of monomer {} is used by "
                            "more than one linkage",
                            attchpt, monomer_idx));
        }
    };
    for (const auto& link : linkages) {
        check(link.monomer_idx1, link.attach_from);
        check(link.monomer_idx2, link.attach_to);
    }
}

/*
 * Handle linkages that use an attachment point which the database monomer
 * assigned to one of their ends doesn't define. For example, R_Me has no R2, so
 * it can't be followed by another residue; the real structure is probably a
 * larger monomer that only complex mode can identify.
 *
 * Outside of complex mode, throw so that the conversion is retried in complex
 * mode. In complex mode there is nothing left to retry, so forget the database
 * match instead; the monomer will then be represented by a SMILES monomer
 * that has the attachment points that are actually used.
 */
void handleLinkagesWithUndefinedAttachmentPoints(
    const RDKit::ROMol& atomistic_mol, std::vector<MonomerMatch>& monomers,
    const std::vector<Linkage>& linkages, bool complex_mode,
    MonomerInfoCache& monomer_info_cache)
{
    auto check = [&](unsigned int monomer_idx, unsigned int attchpt) {
        auto& monomer = monomers[monomer_idx];
        // Linkage detection can change the attachment points of a monomer
        // (e.g. by finding an R3), so a monomer that wasn't found in the
        // database earlier may be found now; check that match too.
        if (!findMonomerIdForBuild(atomistic_mol, monomer,
                                   monomer_info_cache)) {
            return;
        }
        const auto& id = *monomer.database_id;
        auto points = get_attachment_points_for_res(id.symbol, id.chain_type);
        if (std::ranges::any_of(points, [&](const auto& point) {
                return point.first == static_cast<int>(attchpt);
            })) {
            return;
        }
        if (!complex_mode) {
            throw std::runtime_error(
                fmt::format("Monomer {} has no attachment point R{} but is "
                            "linked through it",
                            id.symbol, attchpt));
        }
        PRINT("Monomer {} has no attachment point R{}; using SMILES\n",
              id.symbol, attchpt);
        // Record the lookup as failed so that it isn't repeated.
        monomer.failed_lookup_signature =
            MonomerLookupSignature{monomer.atom_indices, monomer.r1, monomer.r2,
                                   monomer.r3, monomer.terminal_atom};
        monomer.database_id.reset();
    };
    for (const auto& link : linkages) {
        check(link.monomer_idx1, link.attach_from);
        check(link.monomer_idx2, link.attach_to);
    }
}

/*
 * Break an atomistic molecule into monomers
 *
 * Every atom should belong to either 1 or 2 monomers. If an atom belongs to 2
 * monomers, it represents a connection between the two monomers.
 *
 * Input ROMol is labeled as follows:
 * - MONOMER_IDX: index of the monomer the atom belongs to
 * - ATTACH_NUM: attachment point number (1, 2, 3, or NO_ATTACHMENT) for the
 * attachment point the atom represents within the monomer.
 *
 * Returns a list monomer index sets, which represents the atom indices of each
 * monomer.
 */
void identifyMonomers(RDKit::RWMol& atomistic_mol,
                      std::vector<MonomerMatch>& monomers, bool complex_mode,
                      MonomerInfoCache& monomer_info_cache,
                      bool reject_overlapping = false,
                      bool tolerate_missing_atoms = false)
{
    // Approach for identifying monomers:
    // 1. Find all matches with SMARTS queries for amino acids
    // 2. Add side chains to generic matches based on attachment points
    // 3. Identify and group any remaining atoms into 'unclassified' monomers.
    // These are grouped by connectivity.

    // Remove hydrogens that would otherwise not be included in the mapping
    RDKit::MolOps::removeAllHs(atomistic_mol);

    // Maps the monomer index to the atomistic atom index where the sidechain is
    // attached
    std::unordered_map<unsigned int, unsigned int> sidechain_attch_pts;

    // These searches are done in a specific order, from most to least specific
    // query. For example, we want to search with GENERIC_AMINO_ACID_QUERY
    // before GLYCINE_AMINO_ACID_QUERY because the glycine is a substructure of
    // the generic query and would result in incorrect matches. Start with
    // queries that may include R3 attachments (i.e. CYS)
    if (complex_mode) {
        auto& db = MonomerDatabase::instance();
        for (auto& query : db.getComplexMonomerQueries()) {
            addMatchesToMonomers(query, atomistic_mol, monomers,
                                 sidechain_attch_pts, reject_overlapping);
        }
    }
    addMatchesToMonomers(CYSTEINE_QUERY, atomistic_mol, monomers,
                         sidechain_attch_pts, reject_overlapping);
    addMatchesToMonomers(GENERIC_AMINO_ACID_QUERY, atomistic_mol, monomers,
                         sidechain_attch_pts, reject_overlapping);
    addMatchesToMonomers(GLYCINE_AMINO_ACID_QUERY, atomistic_mol, monomers,
                         sidechain_attch_pts, reject_overlapping);
    if (tolerate_missing_atoms) {
        // Residues lacking the atom after the carbonyl carbon are searched
        // last, so that they never take atoms from a complete residue.
        for (const auto* query :
             {&TRUNCATED_CYSTEINE_QUERY, &TRUNCATED_GENERIC_AMINO_ACID_QUERY,
              &TRUNCATED_GLYCINE_AMINO_ACID_QUERY}) {
            addMatchesToMonomers(*query, atomistic_mol, monomers,
                                 sidechain_attch_pts, reject_overlapping);
        }
    }

    // Add sidechains to monomers (if not specified in the above queries)
    for (const auto& [monomer_idx, sidechain_attach] : sidechain_attch_pts) {
        addSidechainToMonomer(atomistic_mol, monomers, monomer_idx,
                              sidechain_attach, monomer_info_cache);
    }
    groupRemainingAtoms(atomistic_mol, monomers, monomer_info_cache);

    for (auto atom : atomistic_mol.atoms()) {
        atom->clearProp(CONTESTED);
    }

    // Every atom should belong to a monomer
    for (const auto& atom : atomistic_mol.atoms()) {
        if (!atom->hasProp(MONOMER_IDX)) {
            throw std::runtime_error(fmt::format(
                "Atom {} does not belong to any monomer", atom->getIdx()));
        }
    }
}

boost::shared_ptr<RDKit::RWMol>
buildMonomerMol(const RDKit::ROMol& atomistic_mol,
                std::vector<MonomerMatch>& monomers,
                std::vector<Linkage>& linkages, bool allow_smiles,
                MonomerInfoCache& monomer_info_cache)
{
    auto monomer_mol = boost::make_shared<RDKit::RWMol>();

    // Start with all atoms in a single peptide chain
    monomer_mol->setProp<bool>(HELM_MODEL, true);

    // In the unique case only one monomer is identified and it has no known
    // monomer definition (meaning it is a SMILES monomer), place the entire
    // structure into a single CHEM smiles monomer.
    if (monomers.size() == 1) {
        auto& monomer = monomers.front();
        auto monomer_id =
            findMonomerIdForBuild(atomistic_mol, monomer, monomer_info_cache);
        if (!monomer_id && allow_smiles) {
            addMonomer(*monomer_mol, RDKit::MolToSmiles(atomistic_mol), 1,
                       "CHEM1", MonomerType::SMILES);
            return monomer_mol;
        }
    }

    int residue_num = 1;
    int prev_chain_idx = -1;
    for (auto& monomer : monomers) {
        if (monomer.chain_idx != prev_chain_idx) {
            // Start a new chain.
            residue_num = 1;
            prev_chain_idx = monomer.chain_idx;
        }
        auto monomer_id =
            findMonomerIdForBuild(atomistic_mol, monomer, monomer_info_cache);
        auto chain_id =
            monomer_id ? fmt::format("{}{}", toString(monomer_id->chain_type),
                                     monomer.chain_idx)
                       : fmt::format("PEPTIDE{}", monomer.chain_idx);

        // If the monomer is known, use its monomer database symbol.
        if (monomer_id) {
            if (monomer_id->chain_type == ChainType::CHEM && !allow_smiles) {
                throw std::runtime_error(
                    "Found a CHEM monomer; retry in complex mode");
            }
            PRINT("addMonomer({}, {}:{})\n", monomer_id->symbol,
                  monomer.chain_idx, residue_num);
            addMonomer(*monomer_mol, monomer_id->symbol, residue_num, chain_id);
        } else if (allow_smiles) {
            auto mol_fragment =
                ExtractMolFragment(atomistic_mol, monomer.atom_indices, false);
            const std::unordered_set<unsigned int> fragment_atoms(
                monomer.atom_indices.begin(), monomer.atom_indices.end());
            const bool has_terminal_r2_oxygen =
                monomer.r2 != NO_ATTACHMENT &&
                monomer.terminal_atom != NO_ATTACHMENT &&
                fragment_atoms.contains(monomer.terminal_atom) &&
                atomistic_mol.getAtomWithIdx(monomer.terminal_atom)
                        ->getAtomicNum() == 8 &&
                atomistic_mol.getBondBetweenAtoms(monomer.r2,
                                                  monomer.terminal_atom);

            static constexpr bool update_label = true;
            static constexpr bool take_ownership = true;
            // We can't use mol_fragment->atoms() because
            // mol_fragment->addAtom() may invalidate iterators.
            // We want to use num_atoms in the loop to not look
            // at the newly added atoms.
            const auto num_atoms = mol_fragment->getNumAtoms();
            for (auto i = 0u; i < num_atoms; ++i) {
                auto at = mol_fragment->getAtomWithIdx(i);
                const auto original_idx =
                    at->getProp<unsigned int>(REFERENCE_IDX);
                if (has_terminal_r2_oxygen &&
                    original_idx == monomer.terminal_atom) {
                    // The terminal oxygen is the R2 leaving group. Label it
                    // instead of adding a second bond to the carbonyl carbon.
                    at->setAtomMapNum(2);
                    continue;
                }
                const unsigned int map_no = original_idx == monomer.r1   ? 1
                                            : original_idx == monomer.r2 ? 2
                                            : original_idx == monomer.r3 ? 3
                                                                         : 0;
                if (map_no == 0 || (map_no == 2 && has_terminal_r2_oxygen)) {
                    continue;
                }

                // R2 and R3 dummies replace bonds removed by fragment
                // extraction. A free R1 can still be represented by a dummy.
                bool has_external_bond = false;
                const auto* original_atom =
                    atomistic_mol.getAtomWithIdx(original_idx);
                for (const auto* neighbor :
                     atomistic_mol.atomNeighbors(original_atom)) {
                    if (!fragment_atoms.contains(neighbor->getIdx())) {
                        has_external_bond = true;
                        break;
                    }
                }
                if (map_no != 1 && !has_external_bond) {
                    continue;
                }

                auto new_at = new RDKit::Atom(0);
                new_at->setProp(RDKit::common_properties::molAtomMapNumber,
                                map_no);
                auto new_at_idx =
                    mol_fragment->addAtom(new_at, update_label, take_ownership);
                mol_fragment->addBond(new_at_idx, at->getIdx(),
                                      RDKit::Bond::SINGLE);
            }
            auto monomer_smiles = RDKit::MolToSmiles(*mol_fragment);

            addMonomer(*monomer_mol, monomer_smiles, residue_num, chain_id,
                       MonomerType::SMILES);
        } else {
            auto msg = fmt::format("Unidentified monomer: {}",
                                   fmt::join(monomer.atom_indices, ", "));
            throw std::runtime_error(msg);
        }
        ++residue_num;
    }

    for (const auto& link : linkages) {
        bool is_custom_bond =
            monomer_mol->getBondBetweenAtoms(link.monomer_idx1,
                                             link.monomer_idx2) != nullptr;
        PRINT("addConnection {}-{} ({}); custom={}\n", link.monomer_idx1,
              link.monomer_idx2, link.to_string(), is_custom_bond);
        addConnection(*monomer_mol, link.monomer_idx1, link.monomer_idx2,
                      link.to_string(), is_custom_bond);
        if (!is_custom_bond && link.to_string() == "R3-R3") {
            addConnection(*monomer_mol, link.monomer_idx2, link.monomer_idx1,
                          link.to_string(), true);
        }
    }
    return monomer_mol;
}

size_t findStartMonomer(const std::vector<int>& parents, size_t current_monomer)
{
    // Find the start monomer by picking arbitrary monomer then following
    // edges until a cycle is detected or the source is reached.
    std::vector<bool> visited(parents.size(), false);
    while (parents[current_monomer] != -1 &&
           !visited[parents[current_monomer]]) {
        visited[current_monomer] = true;
        current_monomer = parents[current_monomer];
    }
    return static_cast<size_t>(current_monomer);
}

void orderMonomers(RDKit::ROMol& atomistic_mol,
                   std::vector<MonomerMatch>& monomers,
                   std::vector<Linkage>& linkages)
{
    // Create adjacency list representation of the monomer connectivity graph
    // that is directed by R2->R1 connections. Other types of connections
    // require inter-chain linkages which are added later in buildMonomerMol().
    std::vector<std::vector<std::pair<size_t, Linkage*>>> adj_list(
        monomers.size());
    std::vector<int> parents(monomers.size(), -1);
    for (auto& link : linkages) {
        if (link.attach_to == 1 && link.attach_from == 2) {
            adj_list[link.monomer_idx1].push_back({link.monomer_idx2, &link});

            // Since the directed bonds always go into R1, each monomer can have
            // at most one parent. Disulfide linkages are ignored for finding
            // the start monomer.
            parents[link.monomer_idx2] = link.monomer_idx1;
        }
    }

    // Build ordered list starting from the best candidate
    std::vector<size_t> new_monomer_order;
    std::vector<bool> visited(monomers.size(), false);
    int chain_idx = 0;

    // Helper function for DFS traversal that follows R2->R1 directionality
    // Updates new_monomer_order and monomers[].chain_idx as a side effect.
    std::function<void(size_t)> dfs = [&](size_t current) {
        monomers[current].chain_idx = chain_idx;
        visited[current] = true;
        new_monomer_order.push_back(current);

        // Only consider R2->R1 connection
        for (auto& [neighbor, link] : adj_list[current]) {
            if (!visited[neighbor] && link->attach_from == 2 &&
                link->attach_to == 1) {
                dfs(neighbor);
                break; // "There can be only one." --Connor MacLeod
            }
        }
    };

    auto find_unvisited_monomer_idx = [&]() -> std::optional<size_t> {
        for (size_t i = 0; i < monomers.size(); ++i) {
            if (!visited[i]) {
                return i;
            }
        }
        return {};
    };

    while (auto unvisited_monomer = find_unvisited_monomer_idx()) {
        auto start_monomer = findStartMonomer(parents, *unvisited_monomer);
        chain_idx++;
        if (chain_idx > 1000) {
            // "Should never happen", but I've seen weird situations that
            // caused this; they are all fixed but I worry I might have missed
            // and unseen one.
            throw std::runtime_error("infinite loop in orderMonomers!");
        }
        dfs(start_monomer);
    }

    // Determine index mapping from old to new order
    std::vector<size_t> index_mapping(monomers.size());
    for (size_t i = 0; i < new_monomer_order.size(); ++i) {
        index_mapping[new_monomer_order[i]] = static_cast<size_t>(i);
    }

    // sort the monomers according to the new order
    std::vector<MonomerMatch> ordered_monomers(monomers.size());
    for (size_t i = 0; i < new_monomer_order.size(); ++i) {
        ordered_monomers[i] = monomers[new_monomer_order[i]];
    }
    monomers = std::move(ordered_monomers);

    // Update linkages with new monomer indices
    for (auto& link : linkages) {
        link.monomer_idx1 = index_mapping[link.monomer_idx1];
        link.monomer_idx2 = index_mapping[link.monomer_idx2];
    }
}

void removeWaters(RDKit::RWMol& mol)
{
    mol.beginBatchEdit();
    auto is_water = [](const RDKit::Atom* atom) {
        const auto res_info = dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
            atom->getMonomerInfo());

        // TODO: This seems like it shouldn't be the job of this function; there
        // should be some sort of separate preprocessing step that removes
        // waters and other unwanted residues
        if (!res_info) {
            return false;
        }
        // strip whitespace from residue name
        auto res_name = res_info->getResidueName();
        res_name.erase(std::remove(res_name.begin(), res_name.end(), ' '),
                       res_name.end());
        if (res_info && res_name == "HOH") {
            return true;
        }
        return false;
    };
    for (auto atom : mol.atoms()) {
        if (is_water(atom)) {
            mol.removeAtom(atom);
        }
    }
    mol.commitBatchEdit();
}

void findChainsAndResidues(const RDKit::ROMol& mol,
                           ChainsAndResidues& chains_and_residues)
{
    // Find all chains and residues in the molecule
    for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
        const auto atom = mol.getAtomWithIdx(i);
        const auto res_info = static_cast<const RDKit::AtomPDBResidueInfo*>(
            atom->getMonomerInfo());

        if (!res_info) {
            if (atom->getAtomicNum() == 1) {
                // This is a hydrogen that is part of a chain, so add it to the
                // chain
                continue;
            }
            throw std::runtime_error(fmt::format(
                "Atom {} does not have residue info", atom->getIdx()));
        }
        const auto chain_id = res_info->getChainId();
        const auto res_num = res_info->getResidueNumber();
        const auto ins_code = res_info->getInsertionCode();
        chains_and_residues[chain_id][std::make_pair(res_num, ins_code)]
            .push_back(i);
    }
}

/*
 * Checks if residue atoms have a bond between them.
 *
 * It does not know anything about residues but check if
 * any of the atoms first list is bound to any of the atoms
 * in the second list.
 *
 * Returns true if there is any bond between the atom lists,
 * false otherwise.
 */
bool residuesHaveInterResidueBond(const RDKit::ROMol& mol,
                                  const std::vector<unsigned int>& atom_idxs1,
                                  const std::vector<unsigned int>& atom_idxs2)
{
    const std::unordered_set<unsigned int> atom_idxs2_set(atom_idxs2.begin(),
                                                          atom_idxs2.end());
    for (auto atom_idx : atom_idxs1) {
        const auto* atom = mol.getAtomWithIdx(atom_idx);
        for (const auto* neighbor : mol.atomNeighbors(atom)) {
            if (atom_idxs2_set.contains(neighbor->getIdx())) {
                return true;
            }
        }
    }
    return false;
}

std::string getMonomerSmiles(RDKit::ROMol& mol,
                             const std::vector<unsigned int>& atom_idxs,
                             const std::string& chain_id,
                             const std::pair<int, std::string>& current_key,
                             int helm_res_num, bool end_of_chain)
{
    // Determine the atoms in current_res that connect to adjacent residues
    std::vector<std::pair<int, int>> attch_idxs; // adjacent res num, atom_idx
    for (auto idx : atom_idxs) {
        const auto at = mol.getAtomWithIdx(idx);
        for (const auto neigh : mol.atomNeighbors(at)) {
            if (neigh->getAtomicNum() == 1 && !neigh->hasProp(CHAIN_HYDROGEN)) {
                // skip Hs
                continue;
            }
            const auto res_info =
                dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
                    neigh->getMonomerInfo());
            const auto key = std::make_pair(res_info->getResidueNumber(),
                                            res_info->getInsertionCode());
            if (key != current_key || res_info->getChainId() != chain_id) {
                // neighbor is in different residue, this will be an attachment
                // point
                attch_idxs.push_back(
                    {res_info->getResidueNumber(), at->getIdx()});
            }
        }
    }

    // This part is difficult; we need to figure out the order of the attachment
    // points on this monomer, Ideally we'd find the backbone and ensure to
    // label them directionally correctly using R2-R1
    const auto pdb_res_num = current_key.first;
    std::ranges::sort(attch_idxs.begin(), attch_idxs.end(),
                      [pdb_res_num](const std::pair<int, int>& a,
                                    const std::pair<int, int>& b) {
                          // we want the most 'adjacent' residue first in terms
                          // of residue ordering; this gets more complicated if
                          // we have different chains
                          const auto a_distance =
                              std::abs(a.first - pdb_res_num);
                          const auto b_distance =
                              std::abs(b.first - pdb_res_num);
                          if (a_distance == b_distance) {
                              return a.first < b.first;
                          }
                          return a_distance < b_distance;
                      });

    static constexpr bool sanitize = false;
    auto mol_fragment = ExtractMolFragment(mol, atom_idxs, sanitize);

    // Add dummy atoms with an attachment point #s
    // For now, all monomers have at least attachment points 1 and 2 so
    // that backbone bonds can be formed (except the beginning monomer)
    int current_attchpt = 1;

    // If this is the beginning of the chain or a branch, start with attachment
    // point 2
    if (!end_of_chain && helm_res_num == 1) {
        current_attchpt = 2;
    }

    static constexpr bool update_label = true;
    static constexpr bool take_ownership = true;
    for (const auto& [_, ref_idx] : attch_idxs) {
        // We can't use mol_fragment->atoms() because
        // mol_fragment->addAtom() may invalidate iterators.
        // We want to use num_atoms in the loop to not look
        // at the newly added atoms.
        const auto num_atoms = mol_fragment->getNumAtoms();
        for (auto i = 0u; i < num_atoms; ++i) {
            auto at = mol_fragment->getAtomWithIdx(i);
            int orig_idx;
            if (at->getPropIfPresent(REFERENCE_IDX, orig_idx) &&
                orig_idx == ref_idx) {
                auto new_at = new RDKit::Atom(0);
                new_at->setProp(RDKit::common_properties::molAtomMapNumber,
                                current_attchpt);
                auto new_at_idx =
                    mol_fragment->addAtom(new_at, update_label, take_ownership);
                mol_fragment->addBond(new_at_idx, at->getIdx(),
                                      RDKit::Bond::SINGLE);
                mol.getAtomWithIdx(orig_idx)->setProp<unsigned int>(
                    MONOMER_MAP_NUM, current_attchpt);
                ++current_attchpt;
            }
        }
    }
    // There should always be enough attachment points so that
    // backbone connections can be made (R1 and R2)
    // TODO: Should this indicate a new chain?
    while (current_attchpt <= MIN_ATTCHPTS) {
        if (end_of_chain && current_attchpt > 1) {
            break;
        }
        auto new_at = new RDKit::Atom(0);
        new_at->setProp(RDKit::common_properties::molAtomMapNumber,
                        current_attchpt);
        mol_fragment->addAtom(new_at, update_label, take_ownership);
        ++current_attchpt;
    }

    // removing hydrogens to keep HELM string readable
    removeHs(*mol_fragment);
    return RDKit::MolToSmiles(*mol_fragment);
}

std::optional<CoreAttachmentMap>
matchMonomerDefinition(const RDKit::ROMol& monomer_frag,
                       const MonomerInfo& monomer_info, bool use_chirality)
{
    auto core_query = parseCoreQuery(*monomer_info.core_smiles);
    if (!core_query) {
        return std::nullopt;
    }
    auto rgroups = parseRGroupQueries(*monomer_info.rgroups);
    if (!rgroups) {
        return std::nullopt;
    }
    // Plain hydrogen rgroups like R1 are unnecessary for matching
    removePlainHydrogenRGroups(*rgroups);
    if (rgroups->size() >= sizeof(size_t) * 8) {
        return std::nullopt;
    }

    RDKit::SubstructMatchParameters match_params;
    match_params.useChirality = use_chirality;
    match_params.uniquify = false;
    // Many matches to check for symmetry
    constexpr unsigned int max_core_matches = 1000;
    match_params.maxMatches = max_core_matches;
    std::optional<CoreAttachmentMap> attachment_atoms;
    const size_t variant_count = size_t{1} << rgroups->size();
    for (size_t mask = 0; mask < variant_count; ++mask) {
        auto variant =
            makeCoreRGroupVariant(*core_query, *rgroups, mask, use_chirality);
        if (!variant) {
            continue;
        }
        // Substructure matching alone would allow extra atoms or bonds.
        if (variant->getNumAtoms() != monomer_frag.getNumAtoms() ||
            variant->getNumBonds() != monomer_frag.getNumBonds()) {
            continue;
        }

        variant->updatePropertyCache(false);
        RDKit::MolOps::setAromaticity(*variant);
        auto matches =
            RDKit::SubstructMatch(monomer_frag, *variant, match_params);
        if (matches.size() >= max_core_matches) {
            PRINT("CORE_SMILES match limit ({}) reached for monomer {}; "
                  "rejecting candidate\n",
                  max_core_matches, monomer_info.symbol.value_or("<unknown>"));
            return std::nullopt;
        }

        for (const auto& match : matches) {
            std::vector<unsigned int> query_to_fragment(variant->getNumAtoms());
            for (const auto& [query_idx, fragment_idx] : match) {
                query_to_fragment[query_idx] = fragment_idx;
            }
            CoreAttachmentMap current_attachment_atoms;
            for (const auto& [number, query_idx] : core_query->attach_points) {
                const auto fragment_idx = query_to_fragment[query_idx];
                const auto original_idx =
                    monomer_frag.getAtomWithIdx(fragment_idx)
                        ->getProp<unsigned int>(REFERENCE_IDX);
                current_attachment_atoms.emplace(number, original_idx);
            }
            // Symmetry away from attachment points does not change the map.
            if (attachment_atoms &&
                *attachment_atoms != current_attachment_atoms) {
                PRINT("Ambiguous CORE_SMILES attachment points for monomer "
                      "{}; rejecting candidate\n",
                      monomer_info.symbol.value_or("<unknown>"));
                return std::nullopt;
            }
            attachment_atoms = std::move(current_attachment_atoms);
        }
    }
    return attachment_atoms;
}

bool sameMonomerUsingCore(RDKit::RWMol& atomistic_mol,
                          const RDKit::ROMol& monomer_frag,
                          const MonomerInfo& monomer_info)
{
    // The PDB residue path historically matches without stereochemistry.
    auto attachment_atoms =
        matchMonomerDefinition(monomer_frag, monomer_info, false);
    if (!attachment_atoms) {
        return false;
    }
    for (const auto& [number, original_idx] : *attachment_atoms) {
        atomistic_mol.getAtomWithIdx(original_idx)
            ->setProp<unsigned int>(MONOMER_MAP_NUM, number);
    }
    return true;
}

bool sameMonomer(RDKit::RWMol& atomistic_mol,
                 const std::vector<unsigned int>& atom_idxs,
                 const MonomerInfo& monomer_info)
{
    // Occasionally SMILES that cannot be kekulized are extracted from atomistic
    // mol, so skip sanitization
    constexpr int debug = 0;
    constexpr bool sanitize = false;

    auto monomer_frag = ExtractMolFragment(atomistic_mol, atom_idxs, sanitize);

    if (monomer_info.core_smiles && !monomer_info.core_smiles->empty() &&
        monomer_info.rgroups && !monomer_info.rgroups->empty() &&
        *monomer_info.rgroups != "\"\"") {
        prepareMonomerFragmentForCoreMatch(*monomer_frag);
        return sameMonomerUsingCore(atomistic_mol, *monomer_frag, monomer_info);
    }

    // Monomer from original atomistic mol and monomer defined by database
    std::unique_ptr<RDKit::RWMol> db_mol(
        RDKit::SmilesToMol(*monomer_info.smiles, debug, sanitize));

    // Remove stereochemistry, atom map numbers, and neutralize the atoms
    // leaving groups are removed since they won't always be included in the
    // residue extracted from the atomistic molecule
    auto clean_mol = [](RDKit::RWMol& mol) {
        RDKit::MolOps::removeStereochemistry(mol);
        mol.beginBatchEdit();
        for (auto at : mol.atoms()) {
            unsigned int map_no;
            if (at->getPropIfPresent(RDKit::common_properties::molAtomMapNumber,
                                     map_no)) {
                // Label parent with this map number so we know which map number
                // the linkage uses
                for (const auto& nbr : mol.atomNeighbors(at)) {
                    nbr->setProp(RDKit::common_properties::molAtomMapNumber,
                                 map_no);
                }

                mol.removeAtom(at);
            }
        }
        mol.commitBatchEdit();
        removeHs(mol);
        // set aromaticity
        RDKit::MolOps::setAromaticity(mol);
    };
    clean_mol(*monomer_frag);
    clean_mol(*db_mol);

    // The DB monomer has had the leaving groups removed, while the residue
    // extracted from the atomistic mol may still have them present if it is at
    // the beginning or end of a chain. As a result, we need to allow for the DB
    // monomer to have one less atom than the residue extracted from the
    // atomistic mol
    auto match = RDKit::SubstructMatch(*monomer_frag,
                                       *db_mol); // (queryAtomIdx, molAtomIdx)

    if (match.size()) {

        // Any unmapped atom in monomer_frag must map to a leaving group in the
        // db_mol create vector of atom indices in the monomer_frag that are not
        // in the match
        for (auto at : monomer_frag->atoms()) {
            int target_idx = at->getIdx();
            auto it = std::find_if(match[0].begin(), match[0].end(),
                                   [target_idx](const std::pair<int, int>& p) {
                                       return p.second == target_idx;
                                   });
            if (it == match[0].end()) {
                // This atom should be terminal, otherwise the match is
                // definitely wrong
                if (at->getDegree() > 1) {
                    return false;
                }

                // Unmatched atoms should be leaving groups, we can check this
                // by matching
                RDKit::ROMol::ADJ_ITER nbrIdx, endNbrs;
                boost::tie(nbrIdx, endNbrs) =
                    monomer_frag->getAtomNeighbors(at);

                it = std::find_if(match[0].begin(), match[0].end(),
                                  [nbrIdx](const std::pair<int, int>& p) {
                                      return p.second ==
                                             static_cast<int>(*nbrIdx);
                                  });
                if (it == match[0].end()) {
                    return false;
                }

                auto db_atom = db_mol->getAtomWithIdx(it->first);
                if (!db_atom->hasProp(
                        RDKit::common_properties::molAtomMapNumber)) {
                    return false;
                }
            }
        }

        // we are mapping atomistic atom indices to attachment point numbers
        // (molAtomMapNumber)
        for (auto [db_idx, at_idx] : match[0]) {
            auto db_at = db_mol->getAtomWithIdx(db_idx);
            auto at = monomer_frag->getAtomWithIdx(at_idx);
            unsigned int map_no;
            if (db_at->getPropIfPresent(
                    RDKit::common_properties::molAtomMapNumber, map_no)) {
                auto ref_idx = at->getProp<unsigned int>(REFERENCE_IDX);
                atomistic_mol.getAtomWithIdx(ref_idx)->setProp<unsigned int>(
                    MONOMER_MAP_NUM, map_no);
            }
        }
        return true;
    }

    return false;
}

int getAttchpt(const RDKit::Atom& monomer, const RDKit::Bond& bond,
               const RDKit::RWMol& atomistic_mol)
{
    // This should be the index of the atom in this monomer
    auto target_atom_idx = bond.getBeginAtomIdx();
    if (atomistic_mol.getAtomWithIdx(target_atom_idx)
            ->getProp<unsigned int>(MONOMER_IDX) != monomer.getIdx()) {
        target_atom_idx = bond.getEndAtomIdx();
    }
    unsigned int attchpt;
    if (atomistic_mol.getAtomWithIdx(target_atom_idx)
            ->getPropIfPresent(MONOMER_MAP_NUM, attchpt)) {
        return attchpt;
    } else {
        return -1;
    }
}

bool areSequentialResidues(const RDKit::Atom* monomer1,
                           const RDKit::Atom* monomer2)
{
    if (get_polymer_id(monomer1) != get_polymer_id(monomer2)) {
        return false;
    }
    auto residue_number1 = get_residue_number(monomer1);
    auto residue_number2 = get_residue_number(monomer2);
    return residue_number1 > residue_number2
               ? residue_number1 - residue_number2 == 1
               : residue_number2 - residue_number1 == 1;
}

bool hasMissingStructureMonomers(const RDKit::ROMol& monomer_mol,
                                 const std::string& polymer_id)
{
    return std::ranges::any_of(monomer_mol.atoms(), [&](const auto* atom) {
        return get_polymer_id(atom) == polymer_id &&
               (atom->hasProp("MISSING_IN_STRUCTURE") ||
                atom->hasProp("INCOMPLETE_IN_STRUCTURE"));
    });
}

bool isCyclicConnection(const RDKit::ROMol& monomer_mol,
                        const RDKit::Atom* begin_monomer,
                        const RDKit::Atom* end_monomer)
{
    const auto polymer_id = get_polymer_id(begin_monomer);
    if (polymer_id != get_polymer_id(end_monomer)) {
        return false;
    }

    unsigned int first_residue = std::numeric_limits<unsigned int>::max();
    unsigned int last_residue = 0;
    unsigned int num_monomers = 0;
    for (const auto* monomer : monomer_mol.atoms()) {
        if (get_polymer_id(monomer) != polymer_id) {
            continue;
        }
        auto residue_number = get_residue_number(monomer);
        first_residue = std::min(first_residue, residue_number);
        last_residue = std::max(last_residue, residue_number);
        ++num_monomers;
    }

    if (num_monomers <= 2) {
        return false;
    }
    auto begin_residue = get_residue_number(begin_monomer);
    auto end_residue = get_residue_number(end_monomer);
    return (begin_residue == first_residue && end_residue == last_residue) ||
           (begin_residue == last_residue && end_residue == first_residue);
}

void detectLinkages(RDKit::RWMol& monomer_mol,
                    const RDKit::RWMol& atomistic_mol)
{
    // Find all linkages between monomers (used when PDB residue info is
    // available)
    for (const auto& bond : atomistic_mol.bonds()) {
        const auto begin_atom = bond->getBeginAtom();
        const auto end_atom = bond->getEndAtom();

        unsigned int begin_monomer_idx =
            std::numeric_limits<unsigned int>::max();
        unsigned int end_monomer_idx = std::numeric_limits<unsigned int>::max();
        if (!begin_atom->getPropIfPresent(MONOMER_IDX, begin_monomer_idx) ||
            !end_atom->getPropIfPresent(MONOMER_IDX, end_monomer_idx)) {
            // One of these is a hydrogen or unmapped for some reason
            continue;
        }

        // Check if this is already present as a backbone linkage
        if (begin_monomer_idx == end_monomer_idx ||
            monomer_mol.getBondBetweenAtoms(begin_monomer_idx,
                                            end_monomer_idx) != nullptr) {
            continue;
        }

        const auto begin_monomer =
            monomer_mol.getAtomWithIdx(begin_monomer_idx);
        const auto end_monomer = monomer_mol.getAtomWithIdx(end_monomer_idx);

        auto begin_attchpt = getAttchpt(*begin_monomer, *bond, atomistic_mol);
        auto end_attchpt = getAttchpt(*end_monomer, *bond, atomistic_mol);

        if (begin_attchpt == -1 || end_attchpt == -1) {
            // This happens when the input atomistic mol has bonds between
            // residues on atoms that are not marked as attachment points in the
            // monomer DB. This is important to capture so that we can determine
            // where we may need to add attachment points.
            auto begin_res_info =
                dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
                    begin_atom->getMonomerInfo());
            auto end_res_info = dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
                end_atom->getMonomerInfo());
            if (begin_res_info && end_res_info) {
                std::cerr << fmt::format(
                    "Bond between residue {}{} in chain {} and residue {}{} "
                    "in chain {} do not correspond to attachment points in "
                    "their residues.\n",
                    begin_res_info->getResidueName(),
                    begin_res_info->getResidueNumber(),
                    begin_res_info->getChainId(),
                    end_res_info->getResidueName(),
                    end_res_info->getResidueNumber(),
                    end_res_info->getChainId());
            } else {
                std::cerr << fmt::format(
                    "Bond between atoms {} and {} in monomers {} and {} do not "
                    "correspond to attachment points in their residues.\n",
                    begin_atom->getIdx(), end_atom->getIdx(),
                    begin_monomer->getProp<std::string>(ATOM_LABEL),
                    end_monomer->getProp<std::string>(ATOM_LABEL));
            }
            continue;
        }

        bool sequential = areSequentialResidues(begin_monomer, end_monomer);
        bool backbone = ((begin_attchpt == 2 && end_attchpt == 1) ||
                         (begin_attchpt == 1 && end_attchpt == 2));
        const auto same_polymer =
            get_polymer_id(begin_monomer) == get_polymer_id(end_monomer);
        const auto enforce_sequential_backbone =
            same_polymer && hasMissingStructureMonomers(
                                monomer_mol, get_polymer_id(begin_monomer));
        bool cyclic_connection =
            isCyclicConnection(monomer_mol, begin_monomer, end_monomer);
        if (enforce_sequential_backbone && backbone && !sequential &&
            !cyclic_connection) {
            // R1-R2 for non sequential monomer residues that is not a cycle.
            // Indicates there were missing residues added between them.
            continue;
        }
        // Backbone connections (R2-R1) should be added in that order when
        // possible.
        if (begin_attchpt == 2 && end_attchpt == 1) {
            addConnection(monomer_mol, begin_monomer_idx, end_monomer_idx,
                          "R2-R1");
        } else if (begin_attchpt == 1 && end_attchpt == 2) {
            addConnection(monomer_mol, end_monomer_idx, begin_monomer_idx,
                          "R2-R1");
        } else if (begin_monomer_idx < end_monomer_idx) {
            addConnection(monomer_mol, begin_monomer_idx, end_monomer_idx,
                          fmt::format("R{}-R{}", begin_attchpt, end_attchpt));
        } else {
            addConnection(monomer_mol, end_monomer_idx, begin_monomer_idx,
                          fmt::format("R{}-R{}", end_attchpt, begin_attchpt));
        }
    }
}

std::string processResidueName(const std::string& res_name)
{
    std::string processed_name = res_name;
    processed_name.erase(
        std::remove_if(processed_name.begin(), processed_name.end(), ::isspace),
        processed_name.end());
    if (processed_name == "HID" || processed_name == "HIE" ||
        processed_name == "HIP") {
        // Normalize histidine protonation states to HIS
        return "HIS";
    }
    return processed_name;
}

std::optional<std::tuple<std::string, std::string, ChainType>>
getHelmInfo(const MonomerDatabase& db, const RDKit::Atom* atom,
            bool has_pdb_codes)
{
    if (has_pdb_codes) {
        // This comes from something like a PDB or MAE file
        auto res_info = dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
            atom->getMonomerInfo());
        auto res_name = res_info->getResidueName();
        auto processed_res_name = processResidueName(res_name);
        return db.getHelmInfo(processed_res_name);
    } else {
        // This comes from a SD file with SUP groups
        auto res_info = dynamic_cast<const RDKit::AtomPDBResidueInfo*>(
            atom->getMonomerInfo());
        std::string sup_class;
        if (!res_info ||
            !atom->getPropIfPresent(SGROUP_PROP_CLASS, sup_class)) {
            return std::nullopt;
        }

        auto pos = BIOVIA_CHAIN_TYPE_MAP.find(sup_class);
        if (pos == BIOVIA_CHAIN_TYPE_MAP.end()) {
            return std::nullopt;
        }
        auto chain_type = pos->second;
        auto res_name =
            res_info->getResidueName(); // this is the label, not the PDB code
        auto smiles = db.getMonomerSmiles(res_name, chain_type);

        if (smiles) {
            return std::make_tuple(res_name, *smiles, chain_type);
        }
        return std::nullopt;
    }
}

enum class SeqresMatchType {
    COMPLETE,         // PDB matches SEQRES, complete atoms
    INCOMPLETE,       // PDB matches SEQRES, missing atoms
    UNKNOWN_RESIDUE,  // No HELM info, use PDB atoms as SMILES
    NONSTANDARD,      // HELM info present but non standard res
    MISSING,          // SEQRES residue not in structure
    NO_MORE_STRUCTURE // SEQRES continues but PDB ended
};

struct SeqresMatchResult {
    SeqresMatchType type;
    std::string pdb_symbol;
    bool is_complete;
};

// Determine what type of match exists between SEQRES and PDB residue
SeqresMatchResult
determineSeqresMatch(const std::string& seqres_symbol, RDKit::RWMol& mol,
                     const std::vector<unsigned int>& atom_idxs,
                     const MonomerDatabase& db, bool has_pdb_codes,
                     bool has_more_structure,
                     MonomerInfoCache& monomer_info_cache)
{
    if (!has_more_structure) {
        return {SeqresMatchType::NO_MORE_STRUCTURE, "", false};
    }

    // Try to get HELM info for PDB residue
    auto helm_info =
        getHelmInfo(db, mol.getAtomWithIdx(atom_idxs[0]), has_pdb_codes);

    std::string pdb_symbol = "";
    bool is_complete = false;

    if (helm_info) {
        pdb_symbol = std::get<0>(*helm_info);
        auto chain_type = std::get<2>(*helm_info);
        const auto& monomer_info =
            monomer_info_cache.get(pdb_symbol, chain_type);
        is_complete = sameMonomer(mol, atom_idxs, monomer_info);
    }
    // Determine match type
    if (pdb_symbol == seqres_symbol && is_complete) {
        return {SeqresMatchType::COMPLETE, pdb_symbol, is_complete};
    } else if (pdb_symbol == seqres_symbol && !is_complete) {
        return {SeqresMatchType::INCOMPLETE, pdb_symbol, is_complete};
    } else if (!helm_info && seqres_symbol == "X") {
        return {SeqresMatchType::UNKNOWN_RESIDUE, pdb_symbol, is_complete};
    } else if (helm_info && seqres_symbol == "X") {
        // Its a known mutation / non standard in the monomerDB
        return {SeqresMatchType::NONSTANDARD, pdb_symbol, is_complete};
    } else {
        // Catches PDB symbol != SEQRES Symbol
        return {SeqresMatchType::MISSING, pdb_symbol, is_complete};
    }
}

std::string getStandaloneSmiles(RDKit::ROMol& mol,
                                const std::vector<unsigned int>& atom_idxs)
{
    // Just smiles without attachment points
    static constexpr bool sanitize = false;
    auto mol_fragment = ExtractMolFragment(mol, atom_idxs, sanitize);

    // Remove hydrogens to keep HELM string readable
    removeHs(*mol_fragment);
    return RDKit::MolToSmiles(*mol_fragment);
}

boost::shared_ptr<RDKit::RWMol>
pdbInfoAtomisticToMM(const RDKit::ROMol& input_mol, bool has_pdb_codes,
                     MonomerInfoCache& monomer_info_cache)
{
    // Make RWMol and remove waters
    RDKit::RWMol mol(input_mol);
    removeWaters(mol);

    // Map chain_id -> {residue mols}
    ChainsAndResidues chains_and_residues;
    findChainsAndResidues(mol, chains_and_residues);

    // SEQRES INFORMATION, ground truth
    std::string seqres;
    std::map<std::string, std::vector<std::string>> chain_to_seqres;
    if (mol.getPropIfPresent("SEQRES", seqres)) {
        boost::json::value parsed = boost::json::parse(seqres);
        chain_to_seqres = boost::json::value_to<
            std::map<std::string, std::vector<std::string>>>(parsed);
    }

    auto& db = MonomerDatabase::instance();

    std::map<ChainType, unsigned int> chain_counts = {{ChainType::PEPTIDE, 0},
                                                      {ChainType::RNA, 0},
                                                      {ChainType::DNA, 0},
                                                      {ChainType::CHEM, 0}};
    auto monomer_mol = boost::make_shared<RDKit::RWMol>();
    std::map<std::tuple<std::string, int, std::string>,
             std::tuple<std::string, int>>
        st_to_mol_monomeric_mapping;
    for (const auto& [chain_id, residues] : chains_and_residues) {
        // Use first residue to determine chain type. We assume that PDB data
        // is correct and there aren't multiple chain types in a single chain.
        // Default chain type is PEPTIDE if not specified.
        auto helm_info = getHelmInfo(
            db, mol.getAtomWithIdx(residues.begin()->second[0]), has_pdb_codes);
        auto chain_type =
            helm_info ? std::get<2>(*helm_info) : ChainType::PEPTIDE;
        auto next_helm_chain_id = [&]() {
            return fmt::format("{}{}", toString(chain_type),
                               ++chain_counts[chain_type]);
        };
        std::string helm_chain_id = next_helm_chain_id();
        // No SEQRES for the chain
        if (chain_to_seqres.find(chain_id) == chain_to_seqres.end()) {
            // Assuming residues are ordered correctly
            size_t res_num = 1;
            std::vector<unsigned int> prev_atom_idxs;
            for (auto residue_iter = residues.begin();
                 residue_iter != residues.end(); ++residue_iter) {
                const auto& [key, atom_idxs] = *residue_iter;
                // A PDB/MAE chain ID can span disconnected fragments, while a
                // HELM polymer ID implies one connected polymer.
                if (has_pdb_codes && !prev_atom_idxs.empty() &&
                    !residuesHaveInterResidueBond(mol, prev_atom_idxs,
                                                  atom_idxs)) {
                    helm_chain_id = next_helm_chain_id();
                    res_num = 1;
                }
                helm_info = getHelmInfo(db, mol.getAtomWithIdx(atom_idxs[0]),
                                        has_pdb_codes);
                auto next_residue_iter = std::next(residue_iter);
                bool end_of_chain = res_num == residues.size();
                if (has_pdb_codes) {
                    end_of_chain =
                        next_residue_iter == residues.end() ||
                        !residuesHaveInterResidueBond(
                            mol, atom_idxs, next_residue_iter->second);
                }
                std::optional<std::string> matched_symbol;
                if (helm_info) {
                    const auto& pdb_symbol = std::get<0>(*helm_info);
                    const auto residue_chain_type = std::get<2>(*helm_info);
                    if (sameMonomer(mol, atom_idxs,
                                    monomer_info_cache.get(
                                        pdb_symbol, residue_chain_type))) {
                        matched_symbol = pdb_symbol;
                    }
                }
                size_t this_monomer;
                if (matched_symbol) {
                    // Standard residue in monomer DB, Verify that the fragment
                    // labeled as the residue matches what is in the monomer
                    // database
                    this_monomer = addMonomer(*monomer_mol, *matched_symbol,
                                              res_num, helm_chain_id);
                } else {
                    auto smiles = getMonomerSmiles(mol, atom_idxs, chain_id,
                                                   key, res_num, end_of_chain);
                    this_monomer =
                        addMonomer(*monomer_mol, smiles, res_num, helm_chain_id,
                                   MonomerType::SMILES);
                }

                // Track which atoms are in which monomer
                for (auto idx : atom_idxs) {
                    mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                        MONOMER_IDX, this_monomer);
                }
                st_to_mol_monomeric_mapping[{chain_id, key.first, key.second}] =
                    {helm_chain_id, res_num};
                prev_atom_idxs = atom_idxs;
                ++res_num;
            }
        } else {
            auto seqres_residues = chain_to_seqres[chain_id];
            size_t prev_monomer_in_chain = std::numeric_limits<size_t>::max();

            // Convert PDB residues to ordered vector for sequential access
            std::vector<std::pair<std::pair<int, std::string>,
                                  std::vector<unsigned int>>>
                ordered_pdb_residues;
            for (const auto& [key, atom_idxs] : residues) {
                ordered_pdb_residues.push_back({key, atom_idxs});
            }

            size_t structure_idx = 0; // Pointer into ordered_pdb_residues
            for (size_t seqres_idx = 0; seqres_idx < seqres_residues.size();
                 seqres_idx++) {
                std::string seqres_symbol = seqres_residues[seqres_idx];
                int seqres_position = seqres_idx + 1; // 1-indexed for HELM
                size_t this_monomer = 1;              // default for compiler

                bool has_more_structure =
                    (structure_idx < ordered_pdb_residues.size());

                // Get PDB residue info if available
                std::pair<int, std::string> pdb_key;
                std::vector<unsigned int> atom_idxs;
                if (has_more_structure) {
                    auto pdb_residue = ordered_pdb_residues[structure_idx];
                    pdb_key = pdb_residue.first;
                    atom_idxs = pdb_residue.second;
                }

                // Determine match type
                auto match = determineSeqresMatch(
                    seqres_symbol, mol, atom_idxs, db, has_pdb_codes,
                    has_more_structure, monomer_info_cache);

                // Process based on match type
                switch (match.type) {
                    case SeqresMatchType::COMPLETE: {
                        PRINT("SEQRES[{}] {} matches PDB res {}:{} - using "
                              "atomistic\n",
                              seqres_idx, seqres_symbol, pdb_key.first,
                              pdb_key.second);
                        this_monomer =
                            addMonomer(*monomer_mol, match.pdb_symbol,
                                       seqres_position, helm_chain_id);
                        // Set MONOMER_IDX for detectLinkages
                        for (auto idx : atom_idxs) {
                            mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                                MONOMER_IDX, this_monomer);
                        }
                        st_to_mol_monomeric_mapping[{chain_id, pdb_key.first,
                                                     pdb_key.second}] = {
                            helm_chain_id, seqres_position};
                        structure_idx++;
                        break;
                    }
                    case SeqresMatchType::INCOMPLETE: {
                        PRINT("SEQRES[{}] {} matches PDB res {}:{} but "
                              "incomplete - using SEQRES\n",
                              seqres_idx, seqres_symbol, pdb_key.first,
                              pdb_key.second);
                        this_monomer =
                            addMonomer(*monomer_mol, seqres_symbol,
                                       seqres_position, helm_chain_id);
                        auto* monomer_atom =
                            monomer_mol->getAtomWithIdx(this_monomer);
                        monomer_atom->setProp("INCOMPLETE_IN_STRUCTURE", true);
                        st_to_mol_monomeric_mapping[{chain_id, pdb_key.first,
                                                     pdb_key.second}] = {
                            helm_chain_id, seqres_position};
                        structure_idx++;
                        break;
                    }
                    case SeqresMatchType::UNKNOWN_RESIDUE: {
                        PRINT("SEQRES[{}] {} MUTATION or UNK (PDB has {} at "
                              "{}:{}) - using smiles from PDB atoms\n",
                              seqres_idx, seqres_symbol, match.pdb_symbol,
                              pdb_key.first, pdb_key.second);
                        bool end_of_chain =
                            static_cast<size_t>(seqres_position) ==
                            seqres_residues.size();
                        auto smiles =
                            getMonomerSmiles(mol, atom_idxs, chain_id, pdb_key,
                                             seqres_position, end_of_chain);
                        this_monomer =
                            addMonomer(*monomer_mol, smiles, seqres_position,
                                       helm_chain_id, MonomerType::SMILES);
                        // Set MONOMER_IDX for detectLinkages
                        for (auto idx : atom_idxs) {
                            mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                                MONOMER_IDX, this_monomer);
                        }
                        st_to_mol_monomeric_mapping[{chain_id, pdb_key.first,
                                                     pdb_key.second}] = {
                            helm_chain_id, seqres_position};
                        structure_idx++;
                        break;
                    }
                    case SeqresMatchType::NONSTANDARD: {
                        PRINT("SEQRES[{}] {} is a known mutation/non-standard "
                              "- using atomistic\n",
                              seqres_idx, match.pdb_symbol);
                        this_monomer =
                            addMonomer(*monomer_mol, match.pdb_symbol,
                                       seqres_position, helm_chain_id);
                        // Set MONOMER_IDX for detectLinkages
                        for (auto idx : atom_idxs) {
                            mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                                MONOMER_IDX, this_monomer);
                        }
                        st_to_mol_monomeric_mapping[{chain_id, pdb_key.first,
                                                     pdb_key.second}] = {
                            helm_chain_id, seqres_position};
                        structure_idx++;
                        break;
                    }
                    case SeqresMatchType::MISSING: {
                        PRINT("SEQRES[{}] {} NOT in structure (PDB has {} at "
                              "{}:{}) - marking missing\n",
                              seqres_idx, seqres_symbol, match.pdb_symbol,
                              pdb_key.first, pdb_key.second);
                        this_monomer =
                            addMonomer(*monomer_mol, seqres_symbol,
                                       seqres_position, helm_chain_id);
                        auto* monomer_atom =
                            monomer_mol->getAtomWithIdx(this_monomer);
                        monomer_atom->setProp("MISSING_IN_STRUCTURE", true);
                        break;
                    }
                    case SeqresMatchType::NO_MORE_STRUCTURE: {
                        PRINT("SEQRES[{}] {} - no more PDB residues - marking "
                              "missing\n",
                              seqres_idx, seqres_symbol);
                        std::vector<unsigned int> empty_atom_idxs;
                        this_monomer =
                            addMonomer(*monomer_mol, seqres_symbol,
                                       seqres_position, helm_chain_id);

                        auto* monomer_atom =
                            monomer_mol->getAtomWithIdx(this_monomer);
                        monomer_atom->setProp("MISSING_IN_STRUCTURE", true);
                        break;
                    }
                }

                // Add backbone connection
                if (prev_monomer_in_chain !=
                    std::numeric_limits<size_t>::max()) {
                    addConnection(*monomer_mol, prev_monomer_in_chain,
                                  this_monomer, "R2-R1");
                }
                prev_monomer_in_chain = this_monomer;
            }

            // ===== Check for extra PDB residues not in SEQRES =====
            // This can include ligands, RNA, PEPTIDES etc.
            size_t ligand_num = 1;
            while (structure_idx < ordered_pdb_residues.size()) {
                auto [key, atom_idxs] = ordered_pdb_residues[structure_idx];
                PRINT("WARNING: PDB residue {}:{} found after SEQRES ended - "
                      "treating as ligands\n",
                      key.first, key.second);

                helm_info = getHelmInfo(db, mol.getAtomWithIdx(atom_idxs[0]),
                                        has_pdb_codes);
                auto chain_type =
                    helm_info ? std::get<2>(*helm_info) : ChainType::CHEM;
                auto ligand_helm_chain_id = fmt::format(
                    "{}{}", toString(chain_type), ++chain_counts[chain_type]);
                std::optional<std::string> matched_symbol;
                if (helm_info) {
                    const auto& pdb_symbol = std::get<0>(*helm_info);
                    if (sameMonomer(
                            mol, atom_idxs,
                            monomer_info_cache.get(pdb_symbol, chain_type))) {
                        matched_symbol = pdb_symbol;
                    }
                }
                size_t this_monomer;
                if (matched_symbol) {
                    this_monomer = addMonomer(*monomer_mol, *matched_symbol,
                                              ligand_num, ligand_helm_chain_id);
                } else {
                    // No attachment points on the SMILES
                    auto smiles = getStandaloneSmiles(mol, atom_idxs);
                    this_monomer =
                        addMonomer(*monomer_mol, smiles, ligand_num,
                                   ligand_helm_chain_id, MonomerType::SMILES);
                }
                // TODO: Do we need to worry about missing atoms?
                for (auto idx : atom_idxs) {
                    mol.getAtomWithIdx(idx)->setProp<unsigned int>(
                        MONOMER_IDX, this_monomer);
                }
                structure_idx++;
            }
        }
    }
    boost::json::value jv =
        boost::json::value_from(st_to_mol_monomeric_mapping);
    std::string stringified_mapping = boost::json::serialize(jv);
    monomer_mol->setProp(ST_TO_MOL_MONOMERIC_MAPPING, stringified_mapping);

    detectLinkages(*monomer_mol, mol);
    return monomer_mol;
}

bool hasPdbResidueInfo(const RDKit::ROMol& mol)
{
    return std::any_of(mol.atoms().begin(), mol.atoms().end(),
                       [](const auto& atom) {
                           return atom->getMonomerInfo() &&
                                  atom->getMonomerInfo()->getMonomerType() ==
                                      RDKit::AtomMonomerInfo::PDBRESIDUE;
                       });
}

void matchMonomersToDatabase(RDKit::RWMol& atomistic_mol,
                             std::vector<MonomerMatch>& monomers,
                             MonomerInfoCache& monomer_info_cache)
{
    for (auto& monomer : monomers) {
        // Try SMILES first, then CORE_SMILES + RGROUPS.
        auto match = findHelmSymbolWithCachedMiss(atomistic_mol, monomer,
                                                  monomer_info_cache);
        if (!match) {
            continue;
        }
        monomer.database_id = std::move(match->id);
        if (!match->attachment_atoms) {
            continue;
        }

        // Use the attachment numbers from the matched core before detecting
        // bonds between monomers.
        // r2prime only informs the earlier grouping decision; discard this
        // provisional second R2 along with the other inferred attachments.
        monomer.r1 = monomer.r2 = monomer.r3 = monomer.r2prime = NO_ATTACHMENT;
        for (const auto idx : monomer.atom_indices) {
            auto* atom = atomistic_mol.getAtomWithIdx(idx);
            const auto attachment = std::find_if(
                match->attachment_atoms->begin(),
                match->attachment_atoms->end(),
                [idx](const auto& entry) { return entry.second == idx; });
            if (attachment == match->attachment_atoms->end()) {
                atom->clearProp(ATTACH_NUM);
                continue;
            }
            const auto attach_num = attachment->first;
            atom->setProp<unsigned int>(MONOMER_MAP_NUM, attach_num);
            atom->setProp<unsigned int>(ATTACH_NUM, attach_num);
            if (attach_num == 1) {
                monomer.r1 = idx;
            } else if (attach_num == 2) {
                monomer.r2 = idx;
            } else if (attach_num == 3) {
                monomer.r3 = idx;
            }
        }
    }
}

boost::shared_ptr<RDKit::RWMol>
smartsBasedToMonomeric(RDKit::RWMol& atomistic_mol, bool complex_mode,
                       MonomerInfoCache& monomer_info_cache)
{
    std::vector<MonomerMatch> monomers;
    identifyMonomers(atomistic_mol, monomers, complex_mode, monomer_info_cache);
    matchMonomersToDatabase(atomistic_mol, monomers, monomer_info_cache);

    std::vector<Linkage> linkages;
    detectLinkages(atomistic_mol, monomers, linkages);
    if (!complex_mode) {
        checkBackboneAttachmentPointsUsedOnce(linkages);
    }
    handleLinkagesWithUndefinedAttachmentPoints(
        atomistic_mol, monomers, linkages, complex_mode, monomer_info_cache);
    orderMonomers(atomistic_mol, monomers, linkages);

    auto allow_smiles = complex_mode;
    auto monomer_mol = buildMonomerMol(atomistic_mol, monomers, linkages,
                                       allow_smiles, monomer_info_cache);
    assignChains(*monomer_mol);
    CopyMolProperties(atomistic_mol, *monomer_mol);
    return monomer_mol;
}

auto make_atomistic_mol = [](auto& input_mol) {
    RDKit::RWMol new_atomistic_mol(input_mol);
    new_atomistic_mol.beginBatchEdit();
    for (const auto* bond : new_atomistic_mol.bonds()) {
        if (bond->getBondType() == RDKit::Bond::ZERO) {
            new_atomistic_mol.removeBond(bond->getBeginAtomIdx(),
                                         bond->getEndAtomIdx());
        }
    }
    new_atomistic_mol.commitBatchEdit();

    // Set reference index for SMILES fragments
    for (auto at : new_atomistic_mol.atoms()) {
        at->setProp(REFERENCE_IDX, at->getIdx());
    }

    neutralizeAtoms(new_atomistic_mol);
    return new_atomistic_mol;
};

/**
 * Identify and order the monomers in mol for addResidueInfo() and
 * getMonomers().
 *
 * Complex mode is used only if a full conversion to monomeric fails without
 * it. In complex mode, overlapping candidate monomers are rejected rather than
 * throwing, since only residue information is needed, not a valid HELM
 * (SHARED-12759). Zero-order bonds are removed first, so that, for example,
 * metal ions coordinated by several side chains don't join those side chains
 * together. Atom indices in the returned atomistic molecule match those in mol.
 */
std::pair<RDKit::RWMol, std::vector<MonomerMatch>>
identifyAndOrderMonomers(const RDKit::ROMol& mol,
                         MonomerInfoCache& monomer_info_cache,
                         bool tolerate_missing_atoms = false)
{
    // Try a full conversion to monomeric and discard the result, just to see
    // if complex_mode is required.
    bool complex_mode = false;
    try {
        auto test_atomistic_mol = make_atomistic_mol(mol);
        static_cast<void>(smartsBasedToMonomeric(
            test_atomistic_mol, complex_mode, monomer_info_cache));
    } catch (std::runtime_error&) {
        complex_mode = true;
    }
    auto atomistic_mol = make_atomistic_mol(mol);

    std::vector<MonomerMatch> monomers;
    identifyMonomers(atomistic_mol, monomers, complex_mode, monomer_info_cache,
                     /*reject_overlapping=*/complex_mode,
                     tolerate_missing_atoms);

    std::vector<Linkage> linkages;
    detectLinkages(atomistic_mol, monomers, linkages);
    orderMonomers(atomistic_mol, monomers, linkages);
    return {std::move(atomistic_mol), std::move(monomers)};
}

std::vector<std::vector<unsigned int>>
getMonomerAtomIndices(const std::vector<MonomerMatch>& monomers)
{
    std::vector<std::vector<unsigned int>> monomers_indices;
    monomers_indices.reserve(monomers.size());
    for (const auto& monomer : monomers) {
        monomers_indices.push_back(monomer.atom_indices);
    }
    return monomers_indices;
}

} // unnamed namespace

boost::shared_ptr<RDKit::RWMol> toMonomeric(const RDKit::ROMol& mol,
                                            bool try_residue_info)
{
    if (mol.getNumAtoms() == 0) {
        throw std::runtime_error(
            "Input molecule has no atoms, cannot convert to "
            "monomeric representation.");
    }

    MonomerInfoCache monomer_info_cache;
    auto atomistic_mol = make_atomistic_mol(mol);

    // First attempt to use residue information to build the monomeric molecule,
    // if the information isn't present fall back to SMARTS-based method
    if (try_residue_info) {
        if (hasPdbResidueInfo(atomistic_mol)) {
            auto monomer_mol =
                pdbInfoAtomisticToMM(atomistic_mol, true, monomer_info_cache);
            assignChains(*monomer_mol);
            CopyMolProperties(mol, *monomer_mol);
            return monomer_mol;
        } else if (processSupGroups(atomistic_mol)) {
            auto monomer_mol =
                pdbInfoAtomisticToMM(atomistic_mol, false, monomer_info_cache);
            assignChains(*monomer_mol);
            CopyMolProperties(mol, *monomer_mol);
            return monomer_mol;
        }
    }

    try {
        return smartsBasedToMonomeric(atomistic_mol, /*complex_mode=*/false,
                                      monomer_info_cache);
    } catch (std::runtime_error& e) {
        PRINT("Error: {}\n", e.what());
        PRINT("Retry with complex mode...\n");
        // Use new atomistic_mol; old one may be littered with properties.
        auto atomistic_mol2 = make_atomistic_mol(mol);
        return smartsBasedToMonomeric(atomistic_mol2, /*complex_mode=*/true,
                                      monomer_info_cache);
    }
}

// If the monomer is an alpha amino acid residue, assign names to the backbone
// atoms. This is used as a fallback when a monomer can't be identified.
void assignBackboneAtomNames(RDKit::ROMol& mol, const MonomerMatch& monomer,
                             const RDKit::ROMol& fragment)
{
    using namespace RDKit::v2::SmilesParse;
    // Return the atom from `mol` corresponding to the atom in `fragment`
    // with index `frag_idx`.
    auto get_atom = [&](unsigned int frag_idx) {
        auto* frag_atom = fragment.getAtomWithIdx(frag_idx);
        auto atom_idx = frag_atom->getProp<unsigned int>(REFERENCE_IDX);
        return mol.getAtomWithIdx(atom_idx);
    };

    auto set_name = [&](auto frag_idx, auto& name) {
        auto* atom = get_atom(frag_idx);
        atom->getMonomerInfo()->setName(name);
    };

    static auto residue_query = MolFromSmarts("N[C;H,H2]C(=O)");
    auto matches = RDKit::SubstructMatch(fragment, *residue_query);
    for (auto& match : matches) {
        auto* n_atom = get_atom(match[0].second);
        if (n_atom->getIdx() == monomer.r1) {
            set_name(match[0].second, " N  ");
            set_name(match[1].second, " CA ");
            set_name(match[2].second, " C  ");
            set_name(match[3].second, " O  ");
            return;
        }
    }
}

RDKit::AtomMonomerInfo* addResidueInfoToAtom(RDKit::Atom& atom, int res_num,
                                             const std::string& chain_id)
{
    auto res_info = std::make_unique<RDKit::AtomPDBResidueInfo>(
        "",                // atomName
        atom.getIdx() + 1, // serialNumber
        "",                // altLoc
        "UNK",             // residueName
        res_num,           // residueNumber
        chain_id,          // chainId
        " "                // insertionCode
    );
    atom.setMonomerInfo(res_info.release());
    return atom.getMonomerInfo();
}

std::vector<std::vector<unsigned int>>
addResidueInfo(RDKit::ROMol& mol, const ResidueInfoOptions& options)
{
    using namespace RDKit::v2::SmilesParse;

    // Precondition: molecule must not have any hydrogen atoms
    for (const auto* atom : mol.atoms()) {
        if (atom->getAtomicNum() == 1) {
            throw std::runtime_error(
                "addResidueInfo: molecule must not contain hydrogen atoms");
        }
    }

    MonomerInfoCache monomer_info_cache;

    auto [atomistic_mol, monomers] = identifyAndOrderMonomers(
        mol, monomer_info_cache, options.tolerate_missing_atoms);

    // First pass: count monomers per chain to identify single-monomer chains.
    std::map<int, int> monomers_per_chain;
    for (const auto& monomer : monomers) {
        monomers_per_chain[monomer.chain_idx]++;
    }

    // Build a mapping from chain_idx to chain letter for multi-monomer chains.
    // Only chains with more than one monomer get assigned letters A, B, C...
    std::map<int, char> chain_idx_to_letter;
    int letter_index = 0;
    for (const auto& [chain_idx, count] : monomers_per_chain) {
        if (count > 1 && letter_index < 26) {
            chain_idx_to_letter[chain_idx] = 'A' + letter_index;
            ++letter_index;
        }
    }

    // For each monomer, extract the atoms and do a substructure search to
    // identify the atom mapping.
    int res_num = 0;
    int prev_chain_idx = -1;
    for (const auto& monomer : monomers) {
        ++res_num;
        if (monomer.chain_idx != prev_chain_idx) {
            // Start a new chain.
            res_num = 1;
            prev_chain_idx = monomer.chain_idx;
        }

        // Systematic chain ID: A, B, C... for chains with more than one
        // monomer. Single-monomer chains get a space.
        std::string chain_id = " ";
        auto it = chain_idx_to_letter.find(monomer.chain_idx);
        if (it != chain_idx_to_letter.end()) {
            chain_id[0] = it->second;
        }

        for (auto atom_idx : monomer.atom_indices) {
            auto* atom = mol.getAtomWithIdx(atom_idx);
            auto* res_info = atom->getMonomerInfo();
            if (res_info == nullptr) {
                res_info = addResidueInfoToAtom(*atom, res_num, chain_id);
            }
            if (atom_idx == monomer.terminal_atom &&
                atom->getAtomicNum() == 8) {
                res_info->setName(" OXT");
            }
        }

        auto fragment =
            ExtractMolFragment(atomistic_mol, monomer.atom_indices, false);

        std::optional<MonomerID> monomer_id;
        if (auto match =
                findHelmSymbol(atomistic_mol, monomer, monomer_info_cache)) {
            monomer_id = std::move(match->id);
        }

        for (auto atom_idx : monomer.atom_indices) {
            auto* atom = mol.getAtomWithIdx(atom_idx);
            atom->setProp(HELM_SYMBOL, monomer_id ? monomer_id->symbol : "");
        }

        if (!monomer_id) {
            assignBackboneAtomNames(mol, monomer, *fragment);
            auto* atom = atomistic_mol.getAtomWithIdx(monomer.atom_indices[0]);
            PRINT("monomer not recognized: {}\n",
                  atom->getMonomerInfo()->getResidueName());
            continue;
        }

        PRINT("monomer recognized: {}\n", monomer_id->symbol);
        const auto& info =
            monomer_info_cache.get(monomer_id->symbol, monomer_id->chain_type);

        // Set the residue name if found. Otherwise we'll either preserve
        // what was in the input or the UNK set by addResidueInfoToAtom().
        if (info.pdbcode) {
            for (auto atom_idx : monomer.atom_indices) {
                auto* atom = mol.getAtomWithIdx(atom_idx);
                atom->getMonomerInfo()->setResidueName(*info.pdbcode);
            }
        }

        // Get a query mol with the OXT removed, because the OXT atom won't
        // be present in the fragment except if this is a C-terminal residue.
        auto qmol = MolFromSmiles(*info.smiles);
        for (auto* at : qmol->atoms()) {
            std::string atom_name;
            if (at->getPropIfPresent("pdbName", atom_name) &&
                atom_name == " OXT") {
                qmol->removeAtom(at->getIdx());
                break;
            }
        }

        auto matches = RDKit::SubstructMatch(*fragment, *qmol);
        if (matches.empty()) {
            assignBackboneAtomNames(mol, monomer, *fragment);
            continue;
        }

        // Atoms have been mapped successfully!
        auto& match = matches[0];
        for (const auto& [query_idx, atom_idx] : match) {
            auto* qatom = qmol->getAtomWithIdx(query_idx);
            std::string atom_name;
            if (qatom->getPropIfPresent("pdbName", atom_name)) {
                auto* frag_atom = fragment->getAtomWithIdx(atom_idx);
                auto orig_idx = frag_atom->getProp<unsigned int>(REFERENCE_IDX);
                auto* atom = mol.getAtomWithIdx(orig_idx);
                atom->getMonomerInfo()->setName(atom_name);
            }
        }
    }
    return getMonomerAtomIndices(monomers);
}

std::vector<std::vector<unsigned int>> getMonomers(const RDKit::ROMol& mol)
{
    MonomerInfoCache monomer_info_cache;
    auto [atomistic_mol, monomers] =
        identifyAndOrderMonomers(mol, monomer_info_cache);
    return getMonomerAtomIndices(monomers);
}

} // namespace rdkit_extensions
} // namespace schrodinger
