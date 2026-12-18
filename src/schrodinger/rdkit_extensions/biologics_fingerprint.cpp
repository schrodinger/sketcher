#include "schrodinger/rdkit_extensions/biologics_fingerprint.h"

#include <rdkit/DataStructs/ExplicitBitVect.h>
#include <rdkit/GraphMol/MonomerInfo.h>
#include <rdkit/GraphMol/MolOps.h>
#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/RWMol.h>
#include <rdkit/GraphMol/Atom.h>
#include <rdkit/GraphMol/AtomIterators.h>

#include <boost/container_hash/hash.hpp>
#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>

#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/helm/to_rdkit.h"
#include "schrodinger/rdkit_extensions/monomer_utils.h"

namespace schrodinger::rdkit_extensions::fingerprint
{

namespace
{

constexpr size_t LENGTH_LANE_COUNT = 8;

/** @brief Layout of the shared Bloom prefix and reserved length region. */
struct FingerprintLayout {
    size_t length_offset;
    size_t length_size;
    size_t length_limit;
};

/** @brief Reserves up to one quarter of the fingerprint for length lanes. */
FingerprintLayout
compute_fingerprint_layout(const BiologicsFingerprintConfig& config)
{
    if (config.fp_size == 0 ||
        config.fp_size > std::numeric_limits<unsigned int>::max()) {
        throw std::invalid_argument(
            "Fingerprint size must be between 1 and UINT_MAX");
    }
    const auto limit = std::min<size_t>(
        config.length_limit, config.fp_size / (4 * LENGTH_LANE_COUNT));
    const auto length_size = LENGTH_LANE_COUNT * limit;
    return {config.fp_size - length_size, length_size, limit};
}

/**
 * @brief Bloom filter interface for hashing fingerprint features.
 *
 * Uses two base hashes to derive the bit positions for each feature key
 * (Kirsch–Mitzenmacher double hashing).
 */
class BloomFilter
{
  private:
    ExplicitBitVect m_bitset;
    const FingerprintLayout m_layout;
    uint32_t k_hashes;

    /** @brief Visits the bit positions for one feature in the Bloom region. */
    void visit_hash_bits(std::string_view item, const auto& visit) const
    {
        const size_t h1 = std::hash<std::string_view>{}(item);
        const size_t h2 = boost::hash_value(item);
        for (uint32_t i = 0; i < k_hashes; ++i) {
            visit(static_cast<unsigned int>((h1 + i * h2) %
                                            m_layout.length_offset));
        }
    }

  public:
    /**
     * @brief Constructs an empty fingerprint.
     * @param layout Shared Bloom prefix and reserved length region.
     * @param k Number of hash positions per feature key.
     */
    explicit BloomFilter(const FingerprintLayout& layout, uint32_t k) :
        m_bitset(layout.length_offset + layout.length_size),
        m_layout(layout),
        k_hashes(k)
    {
    }

    /** @brief Sets a clipped unary prefix in a lane excluded from hashing. */
    void update_length(size_t lane, size_t count)
    {
        const auto offset =
            m_layout.length_offset + lane * m_layout.length_limit;
        const auto limit = std::min(count, m_layout.length_limit);
        for (size_t index = 0; index < limit; ++index) {
            m_bitset.setBit(offset + index);
        }
    }

    /** @brief Inserts a feature by setting its hash positions. */
    void update(std::string_view key)
    {
        visit_hash_bits(key, [this](auto bit) { m_bitset.setBit(bit); });
    }

    /**
     * @brief Collects unset bits shared by a feature's alternative keys.
     * @param key The next alternative key.
     * @param common An empty vector for the first key, or the surviving bits
     * from the previous key.
     * @return Whether any candidate bits remain. Stop on false.
     */
    bool intersect_key(std::string_view key,
                       std::vector<unsigned int>& common) const
    {
        std::vector<unsigned int> bits;
        visit_hash_bits(key, [&](auto bit) {
            if (!m_bitset.getBit(bit)) {
                bits.push_back(bit);
            }
        });
        if (common.empty()) {
            common = std::move(bits);
        } else {
            std::ranges::sort(bits);
            std::erase_if(common, [&](auto bit) {
                return !std::ranges::binary_search(bits, bit);
            });
        }
        return !common.empty();
    }

    /** @brief Sets bits shared by a feature's alternatives. */
    void update(std::span<const unsigned int> common)
    {
        for (const auto bit : common) {
            m_bitset.setBit(bit);
        }
    }

    /**
     * @brief Returns a copy of the fingerprint bitset.
     * Allows for direct serialization or bitwise operations between filters.
     */
    std::unique_ptr<ExplicitBitVect> get_bitset() const noexcept
    {
        return std::make_unique<ExplicitBitVect>(m_bitset);
    }
};

/// Gets biologics type ID without trailing digits
std::string get_polymer_type(const RDKit::Atom* atom)
{
    // Get biologics type ID and strip trailing digits
    std::string polymer_id = get_polymer_id(atom);
    return polymer_id.substr(0, polymer_id.find_first_of("0123456789"));
}

/** @brief Returns the wildcard monomer ID supported by a polymer type. */
std::string_view wildcard_monomer(std::string_view type)
{
    if (type == "PEPTIDE" || type == "CHEM") {
        return "X";
    }
    return type == "RNA" ? "N" : "";
}

/** @brief Appends the member IDs from an atom's MONOMER_LIST property. */
void append_monomer_list_ids(std::string_view list,
                             std::vector<std::string>& choices)
{
    const auto separator_pos = list.find_first_of(",+");
    if (separator_pos == std::string_view::npos) {
        throw std::invalid_argument(
            "HELM monomer lists need multiple members.");
    }
    const auto separator = list[separator_pos];
    while (true) {
        const auto end = list.find_first_of(",+");
        const auto member = list.substr(0, end);
        auto id = member.substr(0, member.find(':'));
        if (id.size() >= 2 && id.front() == '[' && id.back() == ']') {
            id.remove_prefix(1);
            id.remove_suffix(1);
        }
        if (id.empty() ||
            (end != std::string_view::npos && list[end] != separator)) {
            throw std::invalid_argument("Invalid HELM monomer list member.");
        }
        choices.emplace_back(id);
        if (end == std::string_view::npos) {
            return;
        }
        list.remove_prefix(end + 1);
    }
}

/** @brief Reads concrete labels or substitutes the polymer's wildcard ID.
 *  @return Whether any labels were produced.
 */
bool enumerate_monomers(const RDKit::Atom* atom,
                        std::vector<std::string>& choices,
                        bool use_wildcard = false)
{
    choices.clear();
    const auto wildcard = wildcard_monomer(get_polymer_type(atom));
    if (use_wildcard && !wildcard.empty()) {
        choices.emplace_back(wildcard);
        return true;
    }

    std::string label;
    if (atom->getPropIfPresent(MONOMER_LIST, label)) {
        append_monomer_list_ids(label, choices);
    } else {
        if (!atom->getPropIfPresent(ATOM_LABEL, label)) {
            throw std::invalid_argument(fmt::format(
                "Atom {} missing '{}' property", atom->getIdx(), ATOM_LABEL));
        }
        bool is_smiles = false;
        if (atom->getPropIfPresent(SMILES_MONOMER, is_smiles) && is_smiles) {
            std::string canonical;
            if (!atom->getPropIfPresent(CANONICAL_SMILES, canonical) ||
                canonical.empty()) {
                canonical = canonicalize_smiles(label);
            }
            choices.push_back(std::move(canonical));
            return true;
        }
        choices.push_back(std::move(label));
    }

    bool any_residue = false;
    for (const auto& choice : choices) {
        if (choice == "*" || choice == "?") {
            throw std::invalid_argument(fmt::format(
                "Biologics fingerprinting doesn't support HELM '{}' monomers.",
                choice));
        }
        any_residue |= !wildcard.empty() && choice == wildcard;
    }
    if (any_residue) {
        choices.clear();
    } else if (choices.size() > 1) {
        std::ranges::sort(choices);
        const auto duplicates = std::ranges::unique(choices);
        choices.erase(duplicates.begin(), duplicates.end());
    }
    return !choices.empty();
}

/** @brief Returns the first lane of the polymer's total/component pair. */
size_t get_length_lane(std::string_view polymer_type)
{
    if (polymer_type == "PEPTIDE") {
        return 0;
    }
    if (polymer_type == "RNA") {
        return 2;
    }
    if (polymer_type == "CHEM") {
        return 4;
    }
    return 6;
}

/** @brief Counts monomers and measures the largest same-type backbone
 * components. */
std::array<size_t, LENGTH_LANE_COUNT>
compute_length_bounds(const RDKit::ROMol& mol)
{
    std::array<size_t, LENGTH_LANE_COUNT> counts{};
    std::vector<bool> visited(mol.getNumAtoms(), false);
    std::vector<unsigned int> pending;
    for (const auto* atom : mol.atoms()) {
        const auto start = atom->getIdx();
        const auto polymer_type = get_polymer_type(atom);
        const auto lane = get_length_lane(polymer_type);
        ++counts[lane];
        if (visited[start]) {
            continue;
        }
        visited[start] = true;
        pending.push_back(start);
        size_t component_size = 0;
        while (!pending.empty()) {
            const auto current = pending.back();
            pending.pop_back();
            ++component_size;
            for (const auto* bond :
                 mol.atomBonds(mol.getAtomWithIdx(current))) {
                const auto neighbor = bond->getOtherAtomIdx(current);
                std::string linkage;
                if (!visited[neighbor] &&
                    bond->getPropIfPresent(LINKAGE, linkage) &&
                    linkage == BACKBONE_LINKAGE &&
                    get_polymer_type(mol.getAtomWithIdx(neighbor)) ==
                        polymer_type) {
                    visited[neighbor] = true;
                    pending.push_back(neighbor);
                }
            }
        }
        auto& maximum = counts[lane + 1];
        maximum = std::max(maximum, component_size);
    }
    return counts;
}

/// An equal-attachment linkage has the same text in either direction.
bool has_equal_attachment_points(std::string_view linkage)
{
    const auto separator = linkage.find('-');
    return separator != std::string_view::npos &&
           linkage.substr(0, separator) == linkage.substr(separator + 1);
}

bool is_symmetric_connection(const RDKit::Bond* bond, std::string_view linkage)
{
    return bond->getBondType() == RDKit::Bond::SINGLE &&
           has_equal_attachment_points(linkage);
}

/// Appends a bond key in traversal order or canonically for a symmetric bond.
void append_bond_key(const RDKit::Bond* bond, const RDKit::Atom* from,
                     std::string_view from_label, std::string_view to_label,
                     std::string& key, bool canonicalize = false)
{
    std::string attachment_point;
    if (!bond->getPropIfPresent(LINKAGE, attachment_point)) {
        throw std::invalid_argument(fmt::format("Bond {} missing '{}' property",
                                                bond->getIdx(), LINKAGE));
    }

    auto from_type = get_polymer_type(from);
    auto to_type = get_polymer_type(bond->getOtherAtom(from));
    if (canonicalize && is_symmetric_connection(bond, attachment_point) &&
        std::tie(to_label, to_type) < std::tie(from_label, from_type)) {
        std::swap(from_label, to_label);
        std::swap(from_type, to_type);
    }
    fmt::format_to(std::back_inserter(key),
                   "bond:monomer:{}:{}:monomer:{}:{}:{}:{}", from_label,
                   from_type, to_label, to_type,
                   static_cast<int>(bond->getBondType()), attachment_point);
}

/** @brief Hashes the bond keys for one pair of endpoint label sets. */
void hash_bond(BloomFilter& filter, const RDKit::Bond* bond,
               std::span<const std::string> begin_labels,
               std::span<const std::string> end_labels, std::string_view prefix,
               bool canonicalize, std::string& key)
{
    if (begin_labels.empty() || end_labels.empty()) {
        return;
    }
    const bool single_pair = begin_labels.size() == 1 && end_labels.size() == 1;
    std::vector<unsigned int> common;
    for (const auto& begin : begin_labels) {
        for (const auto& end : end_labels) {
            key.assign(prefix);
            append_bond_key(bond, bond->getBeginAtom(), begin, end, key,
                            canonicalize);
            if (single_pair) {
                filter.update(key);
                return;
            }
            if (!filter.intersect_key(key, common)) {
                return;
            }
        }
    }
    filter.update(common);
}

/** @brief Writes a path key with no mask, one masked atom, or all atoms masked.
 */
bool make_path_key(const RDKit::Atom* start, const KmerPath& path,
                   bool use_wildcards, std::vector<std::string>& begin_labels,
                   std::vector<std::string>& end_labels, std::string& key,
                   const RDKit::Atom* masked_atom = nullptr)
{
    key = "sequence";
    const auto* atom = start;
    enumerate_monomers(atom, begin_labels,
                       use_wildcards || atom == masked_atom);
    for (const auto* bond : path) {
        const auto* end = bond->getOtherAtom(atom);
        enumerate_monomers(end, end_labels,
                           use_wildcards || end == masked_atom);
        if (begin_labels.size() != 1 || end_labels.size() != 1) {
            return false;
        }
        key.push_back(':');
        append_bond_key(bond, atom, begin_labels.front(), end_labels.front(),
                        key);
        begin_labels.swap(end_labels);
        atom = end;
    }
    return true;
}

/// Finds the canonical rotation of a cyclic sequence using Booth's
/// algorithm.
int find_canonical_cycle_rotation(std::span<const std::string> atom_names)
{
    const auto n = static_cast<int>(atom_names.size());

    // Helper to access atom names with wraparound (treats sequence as circular)
    auto get_atom = [&](int idx) -> const std::string& {
        return atom_names[idx % n];
    };

    // Failure function for KMP-style matching
    std::vector<int> failure(n * 2, -1);

    // Candidate position for lexicographically minimal rotation
    int candidate_start = 0;

    // Compare positions in doubled sequence to find minimal rotation
    for (int pos = 1; pos < n * 2; ++pos) {
        int matched_len = failure[pos - candidate_start - 1];

        // Find longest prefix match using failure function
        while (matched_len != -1 &&
               get_atom(pos) != get_atom(candidate_start + matched_len + 1)) {
            if (get_atom(pos) < get_atom(candidate_start + matched_len + 1)) {
                candidate_start = pos - matched_len - 1;
            }
            matched_len = failure[matched_len];
        }

        // Update based on comparison result
        if (get_atom(pos) != get_atom(candidate_start + matched_len + 1)) {
            // matched_len must be -1 here (fell through from while loop)
            if (get_atom(pos) < get_atom(candidate_start + matched_len + 1)) {
                candidate_start = pos;
            }
            failure[pos - candidate_start] = -1;
        } else {
            // We have a match (atoms are equal)
            failure[pos - candidate_start] = matched_len + 1;
        }

        // Early termination once we've checked a full cycle
        if (pos - candidate_start >= n) {
            break;
        }
    }

    return candidate_start % n;
}

/** @brief Appends the canonical key for a cycle of concrete monomers. */
bool append_cycle_key(const RDKit::ROMol& mol, const std::vector<int>& cycle,
                      std::vector<std::string>& choices, std::string& key)
{
    std::vector<std::string> labels;
    for (const auto index : cycle) {
        enumerate_monomers(mol.getAtomWithIdx(index), choices);
        if (choices.size() != 1) {
            return false;
        }
        labels.push_back(std::move(choices.front()));
    }
    fmt::format_to(std::back_inserter(key), "cycle:{}", cycle.size());
    auto start_idx = find_canonical_cycle_rotation(labels);
    for (auto i = 0u; i < cycle.size(); ++i) {
        key.push_back(':');
        const auto first = (i + start_idx) % cycle.size();
        const auto second = (first + 1) % cycle.size();
        const auto* bond = mol.getBondBetweenAtoms(cycle[first], cycle[second]);
        const bool forward =
            bond->getBeginAtomIdx() == static_cast<unsigned int>(cycle[first]);
        append_bond_key(bond, bond->getBeginAtom(),
                        labels[forward ? first : second],
                        labels[forward ? second : first], key, true);
    }
    return true;
}

void check_unsupported_features(const RDKit::ROMol& mol)
{
    // Verify molecule is monomeric
    auto atoms_it = mol.atoms();
    std::vector<RDKit::Atom*> atoms{atoms_it.begin(), atoms_it.end()};
    if (!isMonomeric(mol) || !std::ranges::any_of(atoms, [](auto atom) {
            auto info = atom->getMonomerInfo();
            return info && static_cast<const RDKit::AtomPDBResidueInfo*>(info);
        })) {
        throw std::invalid_argument("Molecule must be monomeric (biologics)");
    }

    // repetitions are not supported
    if (std::ranges::any_of(atoms, [](auto atom) {
            return atom->hasProp(REPETITION_DUMMY_ID);
        })) {
        throw std::invalid_argument(
            "Biologics fingerprinting doesn't support monomer repetitions.");
    }
}

/// Reads the linkage of a non-pairing bond used by the fingerprint.
bool get_interesting_linkage(const RDKit::Bond* bond, std::string& linkage)
{
    return bond->getPropIfPresent(LINKAGE, linkage) &&
           !linkage.starts_with("pair");
}

/** @brief Replaces linkages with the primary and any distinct second linkage.
 *  @return Whether the bond had a non-pairing linkage.
 */
bool enumerate_bonds(const RDKit::Bond* bond,
                     std::vector<std::string>& linkages)
{
    linkages.clear();
    std::string primary;
    if (!get_interesting_linkage(bond, primary)) {
        return false;
    }
    linkages.push_back(std::move(primary));

    std::string secondary;
    if (bond->getPropIfPresent(CUSTOM_BOND, secondary) &&
        secondary != linkages.front()) {
        linkages.push_back(std::move(secondary));
    }
    return true;
}

/** @brief Rejects walks revisiting a monomer when emitting wildcard paths. */
bool is_simple_path(const RDKit::Atom* start, const KmerPath& path)
{
    const auto* atom = start;
    for (auto it = path.begin(); it != path.end(); ++it) {
        atom = (*it)->getOtherAtom(atom);
        if (atom == start ||
            std::any_of(path.begin(), it, [atom](const auto* previous) {
                return previous->getBeginAtom() == atom ||
                       previous->getEndAtom() == atom;
            })) {
            return false;
        }
    }
    return true;
}

/// Reports the starting atom so callers can recover the order of each walk.
void walk_kmers(const RDKit::ROMol& mol, unsigned int k, bool cross_symmetric,
                const auto& callback)
{
    if (k < 2) {
        throw std::invalid_argument(
            fmt::format("k must be at least 2, got {}", k));
    }

    KmerPath current_path;
    current_path.reserve(k - 1);
    std::string linkage;

    // Recursive DFS helper
    std::function<void(const RDKit::Atom*, const RDKit::Atom*,
                       const RDKit::Atom*)>
        dfs = [&](const RDKit::Atom* start, const RDKit::Atom* atom,
                  const RDKit::Atom* parent) {
            if (current_path.size() == k - 1) {
                callback(start, current_path);
                return;
            }

            // Explore neighbors via biologics bonds
            for (const auto* bond : mol.atomBonds(atom)) {
                if (!get_interesting_linkage(bond, linkage)) {
                    continue;
                }

                if (bond->getBeginAtom() != atom &&
                    !(cross_symmetric &&
                      is_symmetric_connection(bond, linkage))) {
                    continue;
                }

                const auto* neighbor = bond->getOtherAtom(atom);

                // Don't go backwards
                if (neighbor == parent) {
                    continue;
                }

                // Extend the path
                current_path.push_back(bond);
                dfs(start, neighbor, atom);
                current_path.pop_back(); // Backtrack
            }
        };

    // Start DFS from every monomer atom
    for (const auto* start : mol.atoms()) {
        dfs(start, start, nullptr);
    }
}

} // anonymous namespace

void process_kmers(const RDKit::ROMol& mol, unsigned int k,
                   const std::function<void(const KmerPath&)>& callback)
{
    walk_kmers(mol, k, false, [&](const RDKit::Atom*, const KmerPath& path) {
        callback(path);
    });
}

std::unique_ptr<ExplicitBitVect>
generate_biologics_fingerprint(const RDKit::ROMol& mol,
                               const BiologicsFingerprintConfig& config)
{
    check_unsupported_features(mol);
    if (config.num_hashes == 0) {
        throw std::invalid_argument("Fingerprint hash count must be positive");
    }

    const auto layout = compute_fingerprint_layout(config);
    BloomFilter bloom_filter{layout, config.num_hashes};

    std::string key;
    std::vector<std::string> begin_labels;
    std::vector<std::string> end_labels;
    std::vector<std::string> linkages;
    for (const auto* atom : mol.atoms()) {
        const auto polymer_type = get_polymer_type(atom);
        const auto wildcard = wildcard_monomer(polymer_type);
        if (!wildcard.empty()) {
            bloom_filter.update(
                fmt::format("monomer:{}:{}", wildcard, polymer_type));
        }

        if (!enumerate_monomers(atom, begin_labels)) {
            continue;
        }
        std::vector<unsigned int> common;
        for (const auto& label : begin_labels) {
            key = fmt::format("monomer:{}:{}", label, polymer_type);
            if (begin_labels.size() == 1) {
                bloom_filter.update(key);
            } else if (!bloom_filter.intersect_key(key, common)) {
                break;
            }
        }
        bloom_filter.update(common);
    }

    for (const auto* bond : mol.bonds()) {
        if (!enumerate_bonds(bond, linkages)) {
            continue;
        }
        const auto* begin = bond->getBeginAtom();
        const auto* end = bond->getEndAtom();
        const std::string begin_unknown{
            wildcard_monomer(get_polymer_type(begin))};
        const std::string end_unknown{wildcard_monomer(get_polymer_type(end))};
        const std::span<const std::string> wildcard_begin{
            &begin_unknown, begin_unknown.empty() ? 0u : 1u};
        const std::span<const std::string> wildcard_end{
            &end_unknown, end_unknown.empty() ? 0u : 1u};
        if (config.max_k >= 2) {
            enumerate_monomers(begin, begin_labels);
            enumerate_monomers(end, end_labels);
        }
        const auto& primary = linkages.front();
        for (const auto& linkage : linkages) {
            // The second-linkage key describes both linkages on one bond.
            const auto prefix =
                linkage == primary ? "sequence:"
                                   : fmt::format("second_linkage:{}:", linkage);
            // Asymmetric secondary attachments fix the endpoint order.
            const bool canonicalize =
                linkage == primary || has_equal_attachment_points(linkage);
            hash_bond(bloom_filter, bond, wildcard_begin, wildcard_end, prefix,
                      canonicalize, key);
            if (config.max_k >= 2) {
                hash_bond(bloom_filter, bond, begin_labels, end_labels, prefix,
                          canonicalize, key);
                hash_bond(bloom_filter, bond, wildcard_begin, end_labels,
                          prefix, canonicalize, key);
                hash_bond(bloom_filter, bond, begin_labels, wildcard_end,
                          prefix, canonicalize, key);
            }
        }
    }

    // Two-monomer paths are covered by the bond loop.
    for (unsigned int k = 3; k <= config.max_k; ++k) {
        walk_kmers(
            mol, k, true, [&](const RDKit::Atom* start, const KmerPath& kmer) {
                if (make_path_key(start, kmer, false, begin_labels, end_labels,
                                  key)) {
                    bloom_filter.update(key);
                }
                if (!is_simple_path(start, kmer)) {
                    return;
                }
                if (make_path_key(start, kmer, true, begin_labels, end_labels,
                                  key)) {
                    bloom_filter.update(key);
                }

                // Keep the other labels by masking one position at a time.
                const auto add_single_wildcard = [&](const RDKit::Atom* atom) {
                    if (!wildcard_monomer(get_polymer_type(atom)).empty() &&
                        make_path_key(start, kmer, false, begin_labels,
                                      end_labels, key, atom)) {
                        bloom_filter.update(key);
                    }
                };
                const auto* atom = start;
                add_single_wildcard(atom);
                for (const auto* bond : kmer) {
                    atom = bond->getOtherAtom(atom);
                    add_single_wildcard(atom);
                }
            });
    }

    constexpr bool includeDativeBonds = true;
    std::vector<std::vector<int>> rings;
    if (RDKit::MolOps::findSSSR(mol, rings, includeDativeBonds)) {
        for (const auto& cycle : rings) {
            key.clear();
            if (append_cycle_key(mol, cycle, begin_labels, key)) {
                bloom_filter.update(key);
            }
        }
    }

    if (layout.length_limit != 0) {
        const auto counts = compute_length_bounds(mol);
        for (size_t lane = 0; lane < counts.size(); ++lane) {
            bloom_filter.update_length(lane, counts[lane]);
        }
    }
    return bloom_filter.get_bitset();
}

bool is_substructure_fingerprint_match(const std::string& query_helm,
                                       const std::string& target_helm,
                                       const BiologicsFingerprintConfig& config)
{
    // Convert HELM to RDKit molecules
    auto query_mol = helm::helm_to_rdkit(query_helm);
    if (!query_mol) {
        throw std::invalid_argument(
            fmt::format("Failed to parse query HELM: {}", query_helm));
    }

    auto target_mol = helm::helm_to_rdkit(target_helm);
    if (!target_mol) {
        throw std::invalid_argument(
            fmt::format("Failed to parse target HELM: {}", target_helm));
    }

    // Generate fingerprints
    auto query_fp = generate_biologics_fingerprint(*query_mol, config);
    auto target_fp = generate_biologics_fingerprint(*target_mol, config);

    // Check subset relationship
    return (*query_fp & *target_fp) == *query_fp;
}

} // namespace schrodinger::rdkit_extensions::fingerprint
