#pragma once

#include "schrodinger/rdkit_extensions/definitions.h"

#include <rdkit/DataStructs/ExplicitBitVect.h>

#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace RDKit
{
class ROMol;
class Atom;
class Bond;
} // namespace RDKit

namespace schrodinger::rdkit_extensions::fingerprint
{

/// K-mer path: sequence of bonds connecting k monomers
using KmerPath = std::vector<const RDKit::Bond*>;

/**
 * @brief Processes all k-mer paths from a biologics molecule using a callback.
 *
 * Finds all contiguous sequences of k monomers connected by k-1 bonds.
 * Correctly handles multi-chain structures, branching, and respects
 * bond boundaries (excludes "pair" bonds i.e. hydrogen bonds).
 *
 * @param mol Biologics molecule with monomer annotations
 * @param k K-mer length (must be >= 2)
 * @param callback Function called for each unique k-mer path
 * @throws std::invalid_argument if k < 2 or mol is not monomeric
 */
RDKIT_EXTENSIONS_API void
process_kmers(const RDKit::ROMol& mol, unsigned int k,
              const std::function<void(const KmerPath&)>& callback);

/**
 * @brief Configuration for biologics fingerprint generation.
 */
struct BiologicsFingerprintConfig {
    size_t fp_size = 8192;           ///< Bit vector size
    unsigned int num_hashes = 3;     ///< Hash functions per feature
    unsigned int max_k = 4;          ///< Maximum k-mer length
    unsigned int length_limit = 256; ///< Requested length threshold limit

    constexpr BiologicsFingerprintConfig() = default;
    constexpr BiologicsFingerprintConfig(size_t size, unsigned int hashes,
                                         unsigned int max_k,
                                         unsigned int lengths = 256) :
        fp_size(size),
        num_hashes(hashes),
        max_k(max_k),
        length_limit(lengths)
    {
    }
};

/**
 * @brief Generates a fingerprint for a biologics molecule.
 *
 * Creates a bit-vector fingerprint based on:
 * - Monomer composition, with canonical SMILES for inline monomers
 * - Directed k-mer paths and cycles
 * - Pairs of linkages sharing the same two endpoints
 * - Monomer, bond, and simple directed path keys with wildcard monomer IDs
 * - Total monomer count and largest backbone component size for each of
 *   PEPTIDE, RNA, CHEM, and all remaining polymer types combined
 *
 * Each count sets a prefix of its reserved lane, clipped to the effective
 * length limit. The ordinary bit-subset test therefore checks lower bounds
 * for both counts. Backbone components include only R2-R1 bonds between
 * monomers of the same polymer type, including bonds across chain IDs.
 * Component size is a conservative bound for branched sequences.
 *
 * The default 8192-bit vector has 6144 Bloom bits and 2048 length bits.
 * The length region uses at most one quarter of the vector. Set length_limit
 * to zero for the full-width Bloom layout.
 * Generate query and target fingerprints with the same configuration and
 * regenerate stored fingerprints when the fingerprint features change.
 *
 * Peptide and CHEM use 'X' as the wildcard monomer ID, and RNA uses 'N'.
 * Bond keys include wildcard substitutions for either or both endpoints.
 * Monomer lists and mixtures contribute the shared bits of their alternative
 * monomer and bond keys. Longer exact paths and exact cycles require a single
 * concrete label at each position. Ratios do not affect the screen.
 *
 * @param mol Biologics molecule with monomer annotations
 * @param config Biologics fingerprint configuration
 * @return Explicit bit vector fingerprint
 * @throws std::invalid_argument if the molecule is not monomeric or has
 * unsupported features (including HELM '*' and '?' monomers), fp_size is zero
 * or exceeds UINT_MAX, or num_hashes is zero
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::unique_ptr<ExplicitBitVect>
generate_biologics_fingerprint(const RDKit::ROMol& mol,
                               const BiologicsFingerprintConfig& config = {});

/**
 * @brief Screens a HELM query against a target using fingerprint bit inclusion.
 *
 * Converts HELM strings to molecules, generates fingerprints, and checks
 * if all bits set in the query fingerprint are also set in the target.
 * A passing screen still requires an exact match check.
 *
 * @param query_helm Query structure in HELM notation
 * @param target_helm Target structure in HELM notation
 * @param config Biologics fingerprint configuration
 * @return True if the query passes the fingerprint screen
 * @throws std::invalid_argument if HELM parsing fails or molecules are not
 * monomeric
 */
[[nodiscard]] RDKIT_EXTENSIONS_API bool is_substructure_fingerprint_match(
    const std::string& query_helm, const std::string& target_helm,
    const BiologicsFingerprintConfig& config = {});

} // namespace schrodinger::rdkit_extensions::fingerprint
