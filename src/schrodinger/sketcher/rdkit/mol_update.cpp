#include "schrodinger/sketcher/rdkit/mol_update.h"

#include <algorithm>
#include <vector>

#include <rdkit/GraphMol/Atropisomers.h>
#include <rdkit/GraphMol/CIPLabeler/CIPLabeler.h>
#include <rdkit/GraphMol/CIPLabeler/TooManyNodesException.h>
#include <rdkit/GraphMol/Chirality.h>
#include <rdkit/GraphMol/FileParsers/MolFileStereochem.h>
#include <rdkit/GraphMol/MolOps.h>
#include <rdkit/GraphMol/RWMol.h>

#include "schrodinger/sketcher/rdkit/coord_utils.h"
#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/molops.h"
#include "schrodinger/sketcher/rdkit/sgroup.h"
#include "schrodinger/rdkit_extensions/stereochemistry.h"
#include "schrodinger/rdkit_extensions/constants.h"
#include "schrodinger/sketcher/rdkit/atom_properties.h"

#include <boost/format.hpp>

namespace schrodinger
{
namespace sketcher
{

/**
 * Sketcher-specific assignment of enhanced stereo to all chiral centers. This
 * preserves any assigned enhanced stereo group and their numbering, while
 * assigning new enhanced stereo groups to any chiral centers that lack them.
 */
static void add_enhanced_stereo_to_chiral_atoms(RDKit::ROMol& mol)
{
    // If the chiral flag property is present (i.e. MDL), leave it as-is;
    // otherwise, force the chiral flag "on" (i.e. SMILES, MAE, etc.)
    // The chiral flag state controls how enhanced stereo is assigned below,
    // where the "off" state assigns AND and the "on" state assigns ABS to
    // ungrouped chiral centers.
    int chiral_flag{1};
    if (!mol.getPropIfPresent(RDKit::common_properties::_MolFileChiralFlag,
                              chiral_flag)) {
        mol.setProp(RDKit::common_properties::_MolFileChiralFlag, chiral_flag);
    }

    // Assign enhanced stereo groups to all centers that lack it
    // NOTE: this clears the chiral flag property on the mol
    RDKit::translateChiralFlagToStereoGroups(mol);
}

/**
 * @return whether the given mol has CFG/stereo properties present that would
 * have been read from MDL molblock input
 */
static bool has_molblock_cfgs(RDKit::ROMol& mol)
{
    auto bonds = mol.bonds();
    return std::any_of(bonds.begin(), bonds.end(), [](auto& bond) {
        return bond->getBondType() == RDKit::Bond::SINGLE &&
               (bond->hasProp(RDKit::common_properties::_MolFileBondCfg) ||
                bond->hasProp(RDKit::common_properties::_MolFileBondStereo));
    });
}

/**
 * Convert the wedging info that was read from an MDL molblock into bond
 * directions. If the molecule already has wedged or dashed bonds (e.g. set via
 * RDKit's WedgeBond or SetBondDir after the molblock was read, or from an RDKit
 * pickle of a structure that was edited in the Sketcher), then those take
 * precedence over the molblock's wedging info for the atoms that they start
 * from (SKETCH-2872).
 *
 * Note that this leaves the wedging info on the molecule. It's expected that
 * rdkit_extensions::wedgeMolBonds will be called afterwards, which removes the
 * info that would otherwise go stale.
 */
static void apply_molblock_wedging(RDKit::ROMol& mol)
{
    // record the input bond directions, since reapplyMolBlockWedging will
    // clear them
    std::vector<RDKit::Bond::BondDir> input_bond_dirs;
    input_bond_dirs.reserve(mol.getNumBonds());
    std::vector<bool> atom_has_input_wedge(mol.getNumAtoms(), false);
    for (auto bond : mol.bonds()) {
        input_bond_dirs.push_back(bond->getBondDir());
        if (rdkit_extensions::is_wedge_or_dash(*bond)) {
            atom_has_input_wedge[bond->getBeginAtomIdx()] = true;
        }
    }

    RDKit::Chirality::reapplyMolBlockWedging(mol);

    for (auto bond : mol.bonds()) {
        if (bond->getBondType() == RDKit::Bond::SINGLE &&
            atom_has_input_wedge[bond->getBeginAtomIdx()]) {
            bond->setBondDir(input_bond_dirs[bond->getIdx()]);
        }
    }
}

/**
 * Workaround for RDKit's assignChiralTypesFromBondDirs setting explicit H
 * counts on 3-coordinate chiral atoms (see Chirality.cpp:3533).
 * This wrapper preserves the original explicit H counts and restores them
 * after the call.
 * TODO: After updating with rdkit/rdkit#8872, investigate removing this
 */
static void
assign_chiral_types_from_bond_dirs_preserving_explicit_hs(RDKit::RWMol& mol)
{
    std::vector<unsigned int> initial_num_explicit_hs;
    initial_num_explicit_hs.reserve(mol.getNumAtoms());
    for (auto atom : mol.atoms()) {
        initial_num_explicit_hs.push_back(atom->getNumExplicitHs());
    }

    RDKit::MolOps::assignChiralTypesFromBondDirs(mol);

    // Reset explicit H counts back to their original values and recalculate
    // implicit H counts.
    for (size_t i = 0; auto atom : mol.atoms()) {
        unsigned int initial_explicit_hs = initial_num_explicit_hs[i++];
        if (atom->getNumExplicitHs() != initial_explicit_hs) {
            atom->setNumExplicitHs(initial_explicit_hs);
            atom->updatePropertyCache(/* strict = */ false);
        }
    }
}

/**
 * @return whether any bond that shares an atom with the given bond satisfies
 * the given predicate. The given bond itself is not tested.
 */
template <typename T>
static bool has_adjacent_bond(const RDKit::Bond& bond, const T& predicate)
{
    const auto& mol = bond.getOwningMol();
    for (auto atom : {bond.getBeginAtom(), bond.getEndAtom()}) {
        for (auto adjacent_bond : mol.atomBonds(atom)) {
            if (adjacent_bond != &bond && predicate(*adjacent_bond)) {
                return true;
            }
        }
    }
    return false;
}

/**
 * @return whether the given bond is a double bond that RDKit's
 * setDoubleBondNeighborDirections() will consider for E/Z stereochemistry.
 * This mirrors RDKit's isBondCandidateForStereo(), which isn't exported.
 */
static bool is_stereo_double_bond_candidate(const RDKit::Bond& bond)
{
    if (bond.getBondType() != RDKit::Bond::DOUBLE ||
        bond.getBondDir() == RDKit::Bond::BondDir::EITHERDOUBLE ||
        bond.getBeginAtom()->getDegree() < 2 ||
        bond.getEndAtom()->getDegree() < 2) {
        return false;
    }
    auto ring_info = bond.getOwningMol().getRingInfo();
    return ring_info->numBondRings(bond.getIdx()) == 0 ||
           ring_info->minBondRingSize(bond.getIdx()) >=
               RDKit::Chirality::minRingSizeForDoubleBondStereo;
}

/**
 * Remove the wedges and dashes that are adjacent to a double bond that may have
 * E/Z stereochemistry. RDKit's setDoubleBondNeighborDirections() ignores any
 * wedged or dashed neighbor of a double bond, so the double bond would lose its
 * stereochemistry if that neighbor were the only substituent on one end of it.
 * (RDKit's molblock parser avoids this by clearing all wedges and dashes before
 * it detects double bond stereochemistry.) All other wedges and dashes are
 * left in place, since assignStereochemistry() uses them to redetect
 * atropisomers and may otherwise discard atropisomer stereochemistry. Note
 * that the caller is responsible for restoring the bond directions.
 */
static void clear_wedges_adjacent_to_stereo_double_bonds(RDKit::RWMol& mol)
{
    for (auto bond : mol.bonds()) {
        if (rdkit_extensions::is_wedge_or_dash(*bond) &&
            has_adjacent_bond(*bond, is_stereo_double_bond_candidate)) {
            bond->setBondDir(RDKit::Bond::BondDir::NONE);
        }
    }
}

/**
 * Uses coordinates and bond directions to calculate stereochemistry from
 * scratch.
 */
static void
assign_stereochemistry_with_bond_directions_and_coordinates(RDKit::RWMol& mol)
{
    // Reset the calculated intermediate stereo markers RDKit uses in its stereo
    // assignment so we can recalculate them from scratch. Also store
    // UP/DOWN/WIGGLY bond directions so we can restore them after cleanIt=true.
    for (auto atom : mol.atoms()) {
        atom->setChiralTag(RDKit::Atom::CHI_UNSPECIFIED);
    }
    std::vector<RDKit::Bond::BondDir> bond_dirs;
    bond_dirs.reserve(mol.getNumBonds());
    std::vector<bool> was_crossed_double;
    was_crossed_double.reserve(mol.getNumBonds());
    for (auto bond : mol.bonds()) {
        bond_dirs.push_back(bond->getBondDir());
        // SKETCH-2759: crossed double bonds are marked with EITHERDOUBLE (see
        // mark_input_crossed_double_bonds). assignStereochemistry's
        // stereoPerception replaces that with STEREOANY and may then clear it,
        // so snapshot it so we can restore the canonical pair after the
        // cleanIt=true pass below. Note that STEREOANY on its own doesn't mean
        // that the bond is crossed, since RDKit also uses it for a double bond
        // next to a wavy bond.
        was_crossed_double.push_back(bond->getBondDir() ==
                                     RDKit::Bond::BondDir::EITHERDOUBLE);

        if (bond->getBondDir() == RDKit::Bond::BondDir::ENDDOWNRIGHT ||
            bond->getBondDir() == RDKit::Bond::BondDir::ENDUPRIGHT) {
            bond->setBondDir(RDKit::Bond::BondDir::NONE);
        }

        // assignStereochemistry(cleanIt=true) will not clear
        // atropisomer stereo markers, so we need to do it manually.
        bond->setStereo(RDKit::Bond::BondStereo::STEREONONE);
    }

    // Convert up/down bonds into parities
    assign_chiral_types_from_bond_dirs_preserving_explicit_hs(mol);

    // Detect atropisomer chirality & clean up unwanted/redundant atrop markers:
    // This is currently not done by assignStereochemistry()
    auto conf = mol.getConformer();
    RDKit::Atropisomers::detectAtropisomerChirality(mol, &conf);
    RDKit::MolOps::cleanupAtropisomers(mol);

    // Calculate stereo bond cues from coordinates. RDKit can't calculate
    // stereo bonds without these. The cleared wedges and dashes are restored
    // below.
    clear_wedges_adjacent_to_stereo_double_bonds(mol);
    RDKit::MolOps::setDoubleBondNeighborDirections(mol, &conf);

    // Assign stereo from those parities (primarily for bond stereo)
    rdkit_extensions::UseModernStereoPerception use_modern_stereo;

    bool cleanIt = true;
    bool force = true;
    bool flagPossibleStereoCenters = true;
    RDKit::MolOps::assignStereochemistry(mol, cleanIt, force,
                                         flagPossibleStereoCenters);

    // Restore bond directions. We want to preserve EITHERDOUBLE since
    // it's what we use to draw crossed bonds.
    auto bond_it = bond_dirs.begin();
    auto crossed_it = was_crossed_double.begin();
    for (auto bond : mol.bonds()) {
        if (auto bond_dir = *bond_it++;
            bond_dir == RDKit::Bond::BondDir::BEGINDASH ||
            bond_dir == RDKit::Bond::BondDir::BEGINWEDGE ||
            bond_dir == RDKit::Bond::BondDir::EITHERDOUBLE ||
            bond_dir == RDKit::Bond::BondDir::UNKNOWN) {
            bond->setBondDir(bond_dir);
        }
        if (*crossed_it++) {
            bond->setBondDir(RDKit::Bond::BondDir::EITHERDOUBLE);
            bond->setStereo(RDKit::Bond::BondStereo::STEREOANY);
        }
    }
}

/**
 * Sketcher-specific assignment of CIP labels, which bypasses the assignment
 * after a certain number of cycles or certain exceptions are hit. For this
 * function to work properly, the input mol must have had stereo assigned.
 */
static void assign_CIP_labels(RDKit::RWMol& mol)
{
    // The CIPLabeler cannot handle non-integer bond orders (e.g. query bonds
    // with UNSPECIFIED type). CIP labels are also undefined for query
    // structures, so skip assignment entirely when any query bond is present.
    for (const auto* bond : mol.bonds()) {
        if (bond->hasQuery()) {
            return;
        }
    }

    try {
        // Set in SHARED-11140
        unsigned max_cycles = 2000000;

        RDKit::CIPLabeler::assignCIPLabels(mol, max_cycles);
    } catch (const RDKit::CIPLabeler::MaxIterationsExceeded&) {
        // CIP label calculation "timed out". Some labels will be omitted.
    } catch (const RDKit::CIPLabeler::TooManyNodesException&) {
        // CIP label calculation graph became too big. It's unlikely we hit
        // this, we'll most probably hit the "time out' before. Still,
        // keep any labels we found so far.
    }
}

// If we can't resolve an atoms CIP code (e.g. due to timing out),
// the {cip} placeholder in the label won't be updated to the actual
// code, and the placeholder will be displayed. To prevent this from
// happening, we need to postprocess the labels and remove the ones that
// haven't been replaced.
// We only care about ABS groups because these are the only ones for
// which we show the CIP code in the label (AND/OR groups just show the
// type of the group, which we always know, and for ungrouped atoms we
// only add a label if the CIP code is known).
static void clear_abs_labels_with_unresolved_cip(RDKit::RWMol& mol)
{
    for (const auto& sg : mol.getStereoGroups()) {
        // We only care about the ABS group
        if (sg.getGroupType() == RDKit::StereoGroupType::STEREO_ABSOLUTE) {
            for (auto atom : sg.getAtoms()) {
                if (!atom->hasProp(RDKit::common_properties::_CIPCode)) {
                    atom->clearProp(RDKit::common_properties::atomNote);
                }
            }
        }
    }
}

/**
 * @return whether the given bond is a wavy single bond. This includes bonds
 * read from a molblock that RDKit has marked as having unknown stereochemistry
 * but hasn't (yet) given an UNKNOWN bond direction.
 */
static bool is_wavy_single_bond(const RDKit::Bond& bond)
{
    if (bond.getBondType() != RDKit::Bond::SINGLE) {
        return false;
    }
    int unknown_stereo = 0;
    return bond.getBondDir() == RDKit::Bond::BondDir::UNKNOWN ||
           (bond.getPropIfPresent(RDKit::common_properties::_UnknownStereo,
                                  unknown_stereo) &&
            unknown_stereo);
}

/**
 * Give the crossed double bonds of an input molecule the EITHERDOUBLE bond
 * direction, which is what the Sketcher uses to mark and draw crossed double
 * bonds (SKETCH-2759). Crossed double bonds from a molblock (V2000 stereo flag
 * 3 / V3000 CFG=2) or from CXSMILES (ctu) reach us with STEREOANY and no bond
 * direction. However, RDKit also uses STEREOANY for a double bond next to a
 * wavy bond, and those double bonds aren't crossed, since the wavy bond already
 * shows that the stereochemistry is unknown.
 */
static void mark_input_crossed_double_bonds(RDKit::ROMol& mol)
{
    for (auto bond : mol.bonds()) {
        if (bond->getBondType() == RDKit::Bond::DOUBLE &&
            bond->getStereo() == RDKit::Bond::BondStereo::STEREOANY &&
            !has_adjacent_bond(*bond, is_wavy_single_bond)) {
            bond->setBondDir(RDKit::Bond::BondDir::EITHERDOUBLE);
        }
    }
}

/**
 * Called once when a mol is first brought into the sketcher
 */
void prepare_mol(RDKit::ROMol& mol)
{
    // Make sure valences are available.
    mol.updatePropertyCache(false);

    mark_input_crossed_double_bonds(mol);

    // Add 2D coordinates only if the molecule does not already have them
    // present (ie specified via molblock, SMILES extension, etc.) Note that
    // this call will intentionally keep a 3d conformer if one is found, since
    // Maestro may use that later to align the Sketcher structure with the
    // Maestro workspace structure
    bool coords_generated = update_2d_coordinates(mol);

    // Update all input chiral centers to have enhanced stereo; honors MDL input
    add_enhanced_stereo_to_chiral_atoms(mol);

    // Convert the wedges/dashes from MDL molblock input into bond directions
    if (has_molblock_cfgs(mol)) {
        apply_molblock_wedging(mol);
    }

    // Convert parities back to wedges/dashes. If the input came with
    // coordinates, then honor any wedges that are already present (e.g. from
    // the molblock, set via RDKit's WedgeBond or SetBondDir, or from an RDKit
    // pickle when copying and pasting within the Sketcher) and only add wedges
    // to chiral centers that are missing them (SKETCH-2872). Note that the
    // chiral tags take precedence over any existing wedges that disagree with
    // them; see rdkit_extensions::wedgeMolBonds for details. If we just
    // generated coordinates, then any existing wedges are meaningless, so we
    // recalculate all of them.
    bool keep_existing_wedges = !coords_generated;
    rdkit_extensions::wedgeMolBonds(mol, &mol.getConformer(),
                                    keep_existing_wedges);
}

boost::shared_ptr<RDKit::RWMol>
get_prepared_mol_from_smiles(const std::string& smiles)
{
    try {
        auto mol = rdkit_extensions::to_rdkit(
            smiles, rdkit_extensions::Format::EXTENDED_SMILES);
        prepare_mol(*mol);
        return mol;
    } catch (...) {
        return nullptr;
    }
}

/**
 * Called every time the mol is changed in the sketcher
 */
void update_molecule_on_change(RDKit::RWMol& mol)
{
    // save the simplified stereo annotation as a mol property
    RDKit::Chirality::simplifyEnhancedStereo(
        mol, /*removeAffectedStereoGroups = */ false);

    // Explicitly update the brackets for the sgroups
    update_s_group_brackets(mol);

    // DO NOT REPLACE THIS WITH rdkit_extensions::apply_sanitization(PARTIAL) or
    // any sanitization that includes FINDRADICALS: it will turn atoms with
    // unsatisfied valences (coming from SMARTS) into RADICALs, and we don't
    // want that. See SKETCH-2190 or test_smarts_no_radicals in test_mol_model
    // for more info.
    bool no_strict = false;
    mol.updatePropertyCache(no_strict);
    // update hybridization states so that coordinate calculations produce the
    // correct geometry
    RDKit::MolOps::setConjugation(mol);
    RDKit::MolOps::setHybridization(mol);
    // This is the bare minimum we need to do to be able to detect stereo.
    RDKit::MolOps::symmetrizeSSSR(mol);

    assign_stereochemistry_with_bond_directions_and_coordinates(mol);

    // Generate R/S/E/Z labels
    assign_CIP_labels(mol);

    // Add the newly found chiral atoms to StereoGroups
    add_enhanced_stereo_to_chiral_atoms(mol);

    // Preserve IDs of any new enhanced stereo groups, which includes any
    // groups newly inserted from file/paste input. Run this after
    // cleanupStereoGroups(), because that one only preserves input ids
    RDKit::forwardStereoGroupIds(mol);

    /**
     * note that the ABSOLUTE_STEREO_PREFIX might be stripped away by the
     * rendering code depending on rendering preferences. Note that the molModel
     * remains unaware of these rendering preferences (which are part of
     * sketcherModel) because we want everything in the molModel to be savable
     * as an undoable snapshot. The rendering preferences might get exposed to
     * the GUI in the future and we don't want them to be undoable.
     */
    std::string abs_label =
        rdkit_extensions::ABSOLUTE_STEREO_PREFIX + "({cip})";
    std::string or_label = rdkit_extensions::OR_STEREO_PREFIX + "{id}";
    std::string and_label = rdkit_extensions::AND_STEREO_PREFIX + "{id}";

    // addStereoAnnotations will not clear existing annotations,
    // just override the ones on atoms/bonds that require labels.
    // So we need to clear them ourselves first to get dir of
    // outdated labels.
    for (auto atom : mol.atoms()) {
        atom->clearProp(RDKit::common_properties::atomNote);
    }
    for (auto bond : mol.bonds()) {
        bond->clearProp(RDKit::common_properties::bondNote);
    }

    RDKit::Chirality::addStereoAnnotations(mol, abs_label, or_label, and_label);

    clear_abs_labels_with_unresolved_cip(mol);
}

} // namespace sketcher
} // namespace schrodinger
