#pragma once

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include <rdkit/GraphMol/Atom.h>

namespace RDKit
{
class ROMol;
class RWMol;
} // namespace RDKit

namespace schrodinger::rdkit_extensions
{

/** An atom index, or an R number when is_rgroup is true. */
struct StereoNeighbor {
    unsigned int index;
    bool is_rgroup;
};

/** The chiral tag and bond order before a labeled dummy is removed. */
struct AttachmentStereo {
    unsigned int atom_idx;
    RDKit::Atom::ChiralType chiral_tag;
    std::vector<StereoNeighbor> neighbors;
};

struct CoreQuery {
    std::unique_ptr<RDKit::RWMol> mol;
    // R number -> core atom index
    std::unordered_map<unsigned int, unsigned int> attach_points;
    std::vector<AttachmentStereo> attachment_stereo;
};

struct RGroupQuery {
    unsigned int number;
    std::unique_ptr<RDKit::RWMol> mol;
    int anchor_idx;
    std::optional<AttachmentStereo> anchor_stereo;
};

/**
 * Prepare a monomer's CORE_SMILES as a template for building complete
 * monomers with makeCoreRGroupVariant().
 *
 * CORE_SMILES is the monomer without its leaving groups; each attachment
 * point is a dummy atom labeled _R<n> (e.g. "*NC(C)C(*)=O |$_R1;;;;;_R2;$|").
 * The dummies are not real atoms: when matching against a structure, each
 * attachment point has either the actual leaving-group atoms or no atom at
 * all (the bond to the neighboring monomer). So this function removes the
 * dummies and returns:
 *  - the dummy-free core molecule, with aromaticity perceived;
 *  - attach_points: R number -> index of the core atom the dummy was bonded
 *    to, where makeCoreRGroupVariant() will attach that leaving group;
 *  - attachment_stereo: for attachment atoms that are stereocenters, the
 *    chiral tag and original neighbor order, recorded before the dummies are
 *    removed. RDKit chiral tags are relative to bond order, so the tag must
 *    be corrected after the leaving group's bond replaces the dummy's (see
 *    restoreAttachmentStereo()).
 *
 * @return std::nullopt if the SMILES can't be parsed or has no non-dummy
 *     atoms.
 */
std::optional<CoreQuery> parseCoreQuery(const std::string& core_smiles);

/**
 * Prepare a monomer's RGROUPS (leaving groups) for attachment to its core
 * with makeCoreRGroupVariant().
 *
 * RGROUPS is a JSON object mapping "R<n>" to a SMILES fragment containing
 * exactly one dummy atom, e.g. {"R2": "*O |$_R2;$|"}. The dummy stands for
 * the core atom the leaving group bonds to; its neighbor is the anchor atom.
 * For each entry this returns the R number (from the JSON key), the leaving
 * group with the dummy and explicit hydrogens removed, the index of the
 * anchor atom, and, if the anchor is a stereocenter, its chiral tag and
 * original neighbor order so the tag can be corrected after the anchor is
 * bonded to the core (see restoreAttachmentStereo()).
 *
 * Note that a hydrogen leaving group such as "*[H]" yields a single H atom,
 * not an empty molecule; callers remove these with
 * removePlainHydrogenRGroups().
 *
 * @return std::nullopt if the JSON or any SMILES is invalid, or any entry
 *     does not have exactly one dummy atom with exactly one neighbor.
 */
std::optional<std::vector<RGroupQuery>>
parseRGroupQueries(const std::string& rgroups_json);
/** Exclude plain hydrogen groups, which add no heavy-atom variant. */
void removePlainHydrogenRGroups(std::vector<RGroupQuery>& rgroups);
/** Return null if required stereo cannot be established in the variant. */
std::unique_ptr<RDKit::RWMol>
makeCoreRGroupVariant(const CoreQuery& core,
                      const std::vector<RGroupQuery>& rgroups, size_t mask,
                      bool require_complete_stereo = false);
/**
 * Return a key for looking up candidate monomers by CORE_SMILES + RGROUPS.
 *
 * Applied both to every core/R-group variant in the database (see
 * getEnumeratedCoreRGroupSmiles()) and to fragments of the structure being
 * converted. The key is a pre-filter: any fragment that could match a
 * variant in matchMonomerDefinition() must produce the same key, while extra
 * candidates are rejected by that full match. It is therefore based only on
 * the heavy-atom skeleton (elements, charges, bonds and aromaticity):
 * stereochemistry, hydrogens (explicit, implicit, and at cut bonds),
 * radicals, and atom map numbers are all removed.
 *
 * @return canonical non-isomeric SMILES, or std::nullopt if RDKit fails to
 *     process the molecule.
 */
std::optional<std::string> coreRGroupLookupKey(const RDKit::ROMol& mol);

} // namespace schrodinger::rdkit_extensions
