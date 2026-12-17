
#define BOOST_TEST_MODULE mol_update

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>
#include "../test_common.h"
#include "schrodinger/sketcher/rdkit/mol_update.h"
#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/constants.h"
#include "schrodinger/rdkit_extensions/stereochemistry.h"
#include <algorithm>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <rdkit/GraphMol/Chirality.h>
#include <rdkit/GraphMol/RWMol.h>

namespace RDKit
{
MAKE_ENUM_LOGGABLE(Bond::BondDir)
MAKE_ENUM_LOGGABLE(Bond::BondStereo)
} // namespace RDKit

namespace schrodinger
{
namespace sketcher
{

namespace bdata = boost::unit_test::data;

std::string LIST_QUERY = R"(
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C -14.969697 7.242424 0.000000 0
M  V30 2 [C,N] -13.670659 7.992424 0.000000 0
M  V30 3 C -12.371621 7.242424 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$)";

// SKETCH-2710: a molecule with query bonds (V3000 bond type 8 = "any") and a
// stereocenter must not throw when update_molecule_on_change is called. The
// CIPLabeler cannot handle non-integer (UNSPECIFIED) bond orders produced by
// query bonds, so CIP label assignment must be skipped for such molecules.
std::string QUERY_BOND_WITH_STEREO = R"(
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 11 11 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 1.275976 0.000000 0.000000 0
M  V30 2 C 0.394298 1.213525 0.000000 0
M  V30 3 C -1.032286 0.750000 0.000000 0
M  V30 4 C -1.032286 -0.750000 0.000000 0
M  V30 5 C 0.394298 -1.213525 0.000000 0
M  V30 6 C -2.245812 1.631678 0.000000 0
M  V30 7 C -2.089019 3.123461 0.000000 0
M  V30 8 C -0.718701 3.733566 0.000000 0
M  V30 9 C -3.302545 4.005139 0.000000 0
M  V30 10 N 0.494824 2.851888 0.000000 0
M  V30 11 C -0.561908 5.225349 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 8 1 2
M  V30 2 8 2 3
M  V30 3 8 3 4
M  V30 4 8 4 5
M  V30 5 8 5 1
M  V30 6 1 3 6
M  V30 7 2 6 7
M  V30 8 1 7 8
M  V30 9 1 7 9
M  V30 10 1 8 10
M  V30 11 1 8 11 CFG=1
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEABS ATOMS=(1 8)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
)";

/**
 * Note that [nH] intentionally keeps its fixed H count on import. If an edit
 * later gives it a valence violation, MolModel releases the H using
 * rdkit_extensions::release_h_count_causing_valence_violation.
 */
BOOST_DATA_TEST_CASE(test_prepare_mol_preserves_explicit_h_counts,
                     bdata::make({"[nH]1cccc1", "[nH+]1ccccc1", "[CH3]",
                                  "[PH4]C", "[CH4]C"}),
                     smiles)
{
    auto mol =
        rdkit_extensions::to_rdkit(smiles, rdkit_extensions::Format::SMILES);
    const auto* atom = mol->getAtomWithIdx(0);
    const auto explicit_hs = atom->getNumExplicitHs();
    BOOST_REQUIRE(explicit_hs > 0);
    const auto no_implicit = atom->getNoImplicit();
    const auto valence = atom->getTotalValence();
    const auto violation = atom->hasValenceViolation();

    prepare_mol(*mol);
    BOOST_TEST(atom->getNumExplicitHs() == explicit_hs);
    BOOST_TEST(atom->getNoImplicit() == no_implicit);
    BOOST_TEST(atom->getTotalValence() == valence);
    BOOST_TEST(atom->hasValenceViolation() == violation);
}

BOOST_AUTO_TEST_CASE(test_prepare_mol_preserves_h_atoms)
{
    auto mol = get_prepared_mol_from_smiles("[2H][CH2][H:7]");
    BOOST_REQUIRE(mol);
    BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), 3);
    BOOST_TEST(mol->getAtomWithIdx(0)->getIsotope() == 2);
    BOOST_TEST(mol->getAtomWithIdx(1)->getNumImplicitHs() == 2);
    BOOST_TEST(mol->getAtomWithIdx(2)->getAtomMapNum() == 7);
}

BOOST_AUTO_TEST_CASE(test_prepare_mol_preserves_h_query)
{
    auto mol =
        rdkit_extensions::to_rdkit("[CH3]C", rdkit_extensions::Format::SMARTS);
    const auto* atom = mol->getAtomWithIdx(0);
    BOOST_REQUIRE(atom->hasQuery());
    BOOST_REQUIRE_EQUAL(atom->getNumExplicitHs(), 3);
    prepare_mol(*mol);
    BOOST_TEST(atom->getNumExplicitHs() == 3);
    BOOST_TEST(atom->getNoImplicit());
}

BOOST_AUTO_TEST_CASE(test_update_mol_query_bonds_with_stereo_no_throw)
{
    auto mol = rdkit_extensions::to_rdkit(
        QUERY_BOND_WITH_STEREO, rdkit_extensions::Format::MDL_MOLV3000);
    BOOST_REQUIRE(mol != nullptr);
    // prepare_mol applies wedge bond directions from V3000 CFG fields, which
    // sets CHI tags on atom 3 — needed to trigger CIPLabeler traversal.
    prepare_mol(*mol);
    BOOST_REQUIRE_NO_THROW(update_molecule_on_change(*mol));
}

/**
 * Make sure that prepare_mol flags list queries as dummy atoms
 */
BOOST_AUTO_TEST_CASE(test_prepare_mol_list_query)
{
    auto mol = rdkit_extensions::to_rdkit(
        LIST_QUERY, rdkit_extensions::Format::MDL_MOLV3000);
    BOOST_TEST(mol->getNumAtoms() == 3);

    prepare_mol(*mol);

    // the second atom is a list query, check that it's a dummy atom
    BOOST_TEST(mol->getAtomWithIdx(1)->getAtomicNum() ==
               rdkit_extensions::DUMMY_ATOMIC_NUMBER);
}

// A single stereocenter (atom 3) with the wedge on the C3-C4 bond (bond index
// 2)
static const std::string WEDGED_STEREOCENTER = R"(
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 5 4 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.000000 0.000000 0.000000 0
M  V30 2 C 1.299038 0.750000 0.000000 0
M  V30 3 C 2.598076 -0.000000 0.000000 0
M  V30 4 C 3.897114 0.750000 0.000000 0
M  V30 5 O 2.598076 -1.500000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 3 4 CFG=1
M  V30 4 1 3 5
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEABS ATOMS=(1 3)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
)";

// Two stereocenters (atoms 2 and 4, i.e. atom indices 1 and 3). The first has
// its wedge on the C-F bond (bond index 1) and the second has its wedge on the
// C-Cl bond (bond index 3).
static const std::string TWO_WEDGED_STEREOCENTERS = R"(
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 7 6 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.000000 0.000000 0.000000 0
M  V30 2 C 1.299038 0.750000 0.000000 0
M  V30 3 F 1.299038 2.250000 0.000000 0
M  V30 4 C 2.598076 0.000000 0.000000 0
M  V30 5 Cl 2.598076 -1.500000 0.000000 0
M  V30 6 C 3.897114 0.750000 0.000000 0
M  V30 7 C 5.196152 0.000000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3 CFG=1
M  V30 3 1 2 4
M  V30 4 1 4 5 CFG=1
M  V30 5 1 4 6
M  V30 6 1 6 7
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEABS ATOMS=(2 2 4)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
)";

/**
 * @return the number of wedged or dashed bonds in the molecule. If an atom
 * index is given, then only the bonds that start at that atom are counted.
 */
static auto
count_wedges(const RDKit::ROMol& mol,
             const std::optional<unsigned int> begin_atom_idx = std::nullopt)
{
    auto bonds = mol.bonds();
    return std::count_if(bonds.begin(), bonds.end(), [&](auto bond) {
        return rdkit_extensions::is_wedge_or_dash(*bond) &&
               (!begin_atom_idx.has_value() ||
                bond->getBeginAtomIdx() == *begin_atom_idx);
    });
}

/**
 * @return whether the given atom has a tetrahedral chiral tag
 */
static bool is_chiral(const RDKit::Atom* atom)
{
    return atom->getChiralTag() == RDKit::Atom::CHI_TETRAHEDRAL_CW ||
           atom->getChiralTag() == RDKit::Atom::CHI_TETRAHEDRAL_CCW;
}

/**
 * Load WEDGED_STEREOCENTER and remove its wedge, leaving the chiral tag of the
 * stereocenter (atom index 2) in place. No MDL wedging info is left on the
 * molecule.
 */
static auto get_unwedged_mol()
{
    auto mol = rdkit_extensions::to_rdkit(
        WEDGED_STEREOCENTER, rdkit_extensions::Format::MDL_MOLV3000);
    for (auto bond : mol->bonds()) {
        bond->setBondDir(RDKit::Bond::BondDir::NONE);
        bond->clearProp(RDKit::common_properties::_MolFileBondCfg);
    }
    return mol;
}

/**
 * Load WEDGED_STEREOCENTER, then move the wedge from the C3-C4 bond to the C3-O
 * bond (bond index 3) and remove all of the MDL wedging info. (See
 * test_prepare_mol_existing_wedges_override_molblock_wedging for a molecule
 * where the MDL wedging info is left in place.)
 */
static auto get_mol_with_nonstandard_wedge()
{
    auto mol = get_unwedged_mol();
    auto o_bond = mol->getBondWithIdx(3);
    RDKit::Chirality::wedgeBond(o_bond, o_bond->getBeginAtomIdx(),
                                &mol->getConformer());
    return mol;
}

/**
 * Make the given bond a wedge or a dash
 * @param bond The bond to modify
 * @param bond_dir The direction for the bond. Must be BEGINWEDGE or BEGINDASH.
 * @param as_molblock_info If false, the bond direction is set on the bond. If
 * true, the bond direction is cleared and the wedge or dash is instead stored
 * as MDL wedging info, the same as if it had just been read from a V3000
 * molblock.
 */
static void set_wedge(RDKit::Bond* bond, const RDKit::Bond::BondDir bond_dir,
                      const bool as_molblock_info)
{
    if (as_molblock_info) {
        bond->setBondDir(RDKit::Bond::BondDir::NONE);
        int cfg = bond_dir == RDKit::Bond::BondDir::BEGINWEDGE ? 1 : 3;
        bond->setProp(RDKit::common_properties::_MolFileBondCfg, cfg);
    } else {
        bond->setBondDir(bond_dir);
    }
}

/**
 * SKETCH-2872: wedges set on an RDKit mol with 2D coordinates should be
 * honored, even if there's no MDL wedging info present
 */
BOOST_AUTO_TEST_CASE(test_prepare_mol_keeps_existing_wedges)
{
    auto mol = get_mol_with_nonstandard_wedge();
    auto o_bond = mol->getBondWithIdx(3);
    auto input_dir = o_bond->getBondDir();
    BOOST_REQUIRE(rdkit_extensions::is_wedge_or_dash(*o_bond));
    auto input_chirality = mol->getAtomWithIdx(2)->getChiralTag();

    prepare_mol(*mol);
    BOOST_TEST(o_bond->getBondDir() == input_dir);
    BOOST_TEST(count_wedges(*mol) == 1);

    // make sure that the stereochemistry is unchanged once the sketcher
    // recalculates it from the wedges
    update_molecule_on_change(*mol);
    BOOST_TEST(o_bond->getBondDir() == input_dir);
    BOOST_TEST(mol->getAtomWithIdx(2)->getChiralTag() == input_chirality);
}

/**
 * SKETCH-2872: If an input mol with 2D coordinates has a wedge that contradicts
 * the chiral tag of the atom that it starts from, then the chiral tag takes
 * precedence. The wedge stays on the same bond, but it's flipped so that it
 * agrees with the chiral tag. Otherwise, a molecule with stale bond directions
 * (e.g. one where the conformer was mirrored after the wedges were assigned)
 * would silently have its stereochemistry inverted. This applies regardless of
 * whether the wedge is stored as a bond direction or as MDL wedging info.
 */
BOOST_DATA_TEST_CASE(test_prepare_mol_chiral_tags_override_conflicting_wedges,
                     bdata::make({false, true}), as_molblock_info)
{
    auto mol = get_mol_with_nonstandard_wedge();
    auto chiral_atom = mol->getAtomWithIdx(2);
    auto input_chirality = chiral_atom->getChiralTag();
    BOOST_REQUIRE(is_chiral(chiral_atom));

    // flip the wedge so that it no longer agrees with the chiral tag
    auto o_bond = mol->getBondWithIdx(3);
    auto correct_dir = o_bond->getBondDir();
    auto conflicting_dir = correct_dir == RDKit::Bond::BondDir::BEGINWEDGE
                               ? RDKit::Bond::BondDir::BEGINDASH
                               : RDKit::Bond::BondDir::BEGINWEDGE;
    set_wedge(o_bond, conflicting_dir, as_molblock_info);

    prepare_mol(*mol);
    BOOST_TEST(o_bond->getBondDir() == correct_dir);
    BOOST_TEST(count_wedges(*mol) == 1);

    update_molecule_on_change(*mol);
    BOOST_TEST(o_bond->getBondDir() == correct_dir);
    BOOST_TEST(chiral_atom->getChiralTag() == input_chirality);
}

/**
 * A wedge that starts at a non-chiral atom and ends at a stereocenter says
 * nothing about that stereocenter. If it's the only wedge touching the
 * stereocenter, then it must not prevent the stereocenter from getting a wedge
 * of its own, since the stereochemistry would be lost otherwise. This applies
 * regardless of whether the wedge is stored as a bond direction or as MDL
 * wedging info.
 */
BOOST_DATA_TEST_CASE(test_prepare_mol_wedge_pointing_into_stereocenter,
                     bdata::make({false, true}), as_molblock_info)
{
    const unsigned int CHIRAL_ATOM_IDX = 2;
    auto mol = get_unwedged_mol();
    auto chiral_atom = mol->getAtomWithIdx(CHIRAL_ATOM_IDX);
    auto input_chirality = chiral_atom->getChiralTag();
    BOOST_REQUIRE(is_chiral(chiral_atom));

    // the C2-C3 bond starts at C2, which isn't a stereocenter
    auto incoming_bond = mol->getBondWithIdx(1);
    BOOST_REQUIRE(incoming_bond->getEndAtomIdx() == CHIRAL_ATOM_IDX);
    set_wedge(incoming_bond, RDKit::Bond::BondDir::BEGINWEDGE,
              as_molblock_info);

    prepare_mol(*mol);
    // the only wedge should now be one that starts at the stereocenter. (Note
    // that RDKit may have picked the C2-C3 bond for that wedge, in which case
    // it will have swapped the bond's start and end atoms.)
    BOOST_TEST(count_wedges(*mol, CHIRAL_ATOM_IDX) == 1);
    BOOST_TEST(count_wedges(*mol) == 1);

    update_molecule_on_change(*mol);
    BOOST_TEST(chiral_atom->getChiralTag() == input_chirality);
}

/**
 * A wedge that starts at a non-chiral atom and ends at a stereocenter should be
 * kept if the stereocenter already has a wedge of its own
 */
BOOST_AUTO_TEST_CASE(test_prepare_mol_keeps_extra_wedge_into_stereocenter)
{
    auto mol = get_mol_with_nonstandard_wedge();
    auto chiral_atom = mol->getAtomWithIdx(2);
    auto input_chirality = chiral_atom->getChiralTag();
    auto o_bond = mol->getBondWithIdx(3);
    auto input_dir = o_bond->getBondDir();
    auto incoming_bond = mol->getBondWithIdx(1);
    BOOST_REQUIRE(incoming_bond->getEndAtomIdx() == chiral_atom->getIdx());
    incoming_bond->setBondDir(RDKit::Bond::BondDir::BEGINWEDGE);

    prepare_mol(*mol);
    BOOST_TEST(incoming_bond->getBondDir() == RDKit::Bond::BondDir::BEGINWEDGE);
    BOOST_TEST(incoming_bond->getEndAtomIdx() == chiral_atom->getIdx());
    BOOST_TEST(o_bond->getBondDir() == input_dir);
    BOOST_TEST(count_wedges(*mol) == 2);

    update_molecule_on_change(*mol);
    BOOST_TEST(chiral_atom->getChiralTag() == input_chirality);
}

/**
 * Wavy bonds on an input mol with 2D coordinates should be kept. If the wavy
 * bond was read from a molblock, then its MDL wedging info should be kept as
 * well, since RDKit's CXSMILES writer uses it.
 */
BOOST_DATA_TEST_CASE(test_prepare_mol_keeps_wavy_bonds,
                     bdata::make({false, true}), has_molblock_info)
{
    using RDKit::common_properties::_MolFileBondCfg;
    const int WAVY_CFG = 2;
    auto mol = get_mol_with_nonstandard_wedge();
    auto o_bond = mol->getBondWithIdx(3);
    auto input_dir = o_bond->getBondDir();
    // the C1-C2 bond doesn't touch the stereocenter
    auto wavy_bond = mol->getBondWithIdx(0);
    wavy_bond->setBondDir(RDKit::Bond::BondDir::UNKNOWN);
    if (has_molblock_info) {
        wavy_bond->setProp(_MolFileBondCfg, WAVY_CFG);
    }

    prepare_mol(*mol);
    BOOST_TEST(wavy_bond->getBondDir() == RDKit::Bond::BondDir::UNKNOWN);
    BOOST_TEST(o_bond->getBondDir() == input_dir);
    BOOST_TEST(count_wedges(*mol) == 1);
    if (has_molblock_info) {
        int cfg = 0;
        BOOST_TEST(wavy_bond->getPropIfPresent(_MolFileBondCfg, cfg));
        BOOST_TEST(cfg == WAVY_CFG);
    }

    update_molecule_on_change(*mol);
    BOOST_TEST(wavy_bond->getBondDir() == RDKit::Bond::BondDir::UNKNOWN);
    BOOST_TEST(o_bond->getBondDir() == input_dir);
}

/**
 * If the input has no coordinates, then any existing bond directions are
 * meaningless and should be recalculated
 */
BOOST_AUTO_TEST_CASE(test_prepare_mol_recalculates_wedges_without_coords)
{
    const unsigned int CHIRAL_ATOM_IDX = 2;
    auto mol = get_mol_with_nonstandard_wedge();
    auto chiral_atom = mol->getAtomWithIdx(CHIRAL_ATOM_IDX);
    auto input_chirality = chiral_atom->getChiralTag();
    // add a wedge to a bond that doesn't touch a stereocenter, which no
    // wedging calculation would ever produce
    auto non_chiral_bond = mol->getBondWithIdx(0);
    non_chiral_bond->setBondDir(RDKit::Bond::BondDir::BEGINWEDGE);
    mol->clearConformers();

    prepare_mol(*mol);
    BOOST_TEST(non_chiral_bond->getBondDir() == RDKit::Bond::BondDir::NONE);
    // the stereocenter should still have exactly one wedge
    BOOST_TEST(count_wedges(*mol, CHIRAL_ATOM_IDX) == 1);
    BOOST_TEST(count_wedges(*mol) == 1);

    // the new wedge must describe the same stereochemistry using the new
    // coordinates
    update_molecule_on_change(*mol);
    BOOST_TEST(chiral_atom->getChiralTag() == input_chirality);
}

/**
 * SKETCH-2872: A molecule that was read from a molblock still has its MDL
 * wedging info, even if wedges were then set on it using RDKit. Those wedges
 * must take precedence over the MDL wedging info for the stereocenter that they
 * start from, while the MDL wedging info must still be used for the other
 * stereocenters.
 */
BOOST_AUTO_TEST_CASE(test_prepare_mol_existing_wedges_override_molblock_wedging)
{
    auto mol = rdkit_extensions::to_rdkit(
        TWO_WEDGED_STEREOCENTERS, rdkit_extensions::Format::MDL_MOLV3000);
    auto first_chiral_atom = mol->getAtomWithIdx(1);
    auto second_chiral_atom = mol->getAtomWithIdx(3);
    BOOST_REQUIRE(is_chiral(first_chiral_atom));
    BOOST_REQUIRE(is_chiral(second_chiral_atom));
    auto first_input_chirality = first_chiral_atom->getChiralTag();
    auto second_input_chirality = second_chiral_atom->getChiralTag();

    auto f_bond = mol->getBondWithIdx(1);
    auto cl_bond = mol->getBondWithIdx(3);
    BOOST_REQUIRE(f_bond->hasProp(RDKit::common_properties::_MolFileBondCfg));
    BOOST_REQUIRE(cl_bond->hasProp(RDKit::common_properties::_MolFileBondCfg));
    // RDKit's molblock parser clears the bond directions once it has
    // determined the chiral tags
    BOOST_REQUIRE(count_wedges(*mol) == 0);

    // put the first stereocenter's wedge on the bond between the two
    // stereocenters, without touching the MDL wedging info
    auto moved_bond = mol->getBondWithIdx(2);
    BOOST_REQUIRE(moved_bond->getBeginAtomIdx() == first_chiral_atom->getIdx());
    RDKit::Chirality::wedgeBond(moved_bond, moved_bond->getBeginAtomIdx(),
                                &mol->getConformer());
    auto moved_dir = moved_bond->getBondDir();
    BOOST_REQUIRE(rdkit_extensions::is_wedge_or_dash(*moved_bond));

    prepare_mol(*mol);
    BOOST_TEST(moved_bond->getBondDir() == moved_dir);
    BOOST_TEST(f_bond->getBondDir() == RDKit::Bond::BondDir::NONE);
    BOOST_TEST(cl_bond->getBondDir() == RDKit::Bond::BondDir::BEGINWEDGE);
    BOOST_TEST(count_wedges(*mol) == 2);

    update_molecule_on_change(*mol);
    BOOST_TEST(moved_bond->getBondDir() == moved_dir);
    BOOST_TEST(count_wedges(*mol) == 2);
    BOOST_TEST(first_chiral_atom->getChiralTag() == first_input_chirality);
    BOOST_TEST(second_chiral_atom->getChiralTag() == second_input_chirality);
}

/**
 * SKETCH-2872: Import a molblock, move one of its wedges, and then round-trip
 * the molecule through an RDKit pickle, which is what happens when copying and
 * pasting within the Sketcher. The pickle includes private properties, so stale
 * MDL wedging info must not be left on the molecule; otherwise it would
 * override the moved wedge when the molecule is pasted.
 */
BOOST_AUTO_TEST_CASE(test_prepare_mol_moved_molblock_wedge_survives_pickle)
{
    using RDKit::common_properties::_MolFileBondCfg;
    auto mol = rdkit_extensions::to_rdkit(
        TWO_WEDGED_STEREOCENTERS, rdkit_extensions::Format::MDL_MOLV3000);
    prepare_mol(*mol);
    update_molecule_on_change(*mol);
    auto f_bond = mol->getBondWithIdx(1);
    auto cl_bond = mol->getBondWithIdx(3);
    BOOST_REQUIRE(f_bond->getBondDir() == RDKit::Bond::BondDir::BEGINWEDGE);
    BOOST_REQUIRE(cl_bond->getBondDir() == RDKit::Bond::BondDir::BEGINWEDGE);
    // the wedges are now stored as bond directions, so the MDL wedging info
    // should be gone
    for (auto bond : mol->bonds()) {
        BOOST_TEST(!bond->hasProp(_MolFileBondCfg));
    }
    auto first_input_chirality = mol->getAtomWithIdx(1)->getChiralTag();
    auto second_input_chirality = mol->getAtomWithIdx(3)->getChiralTag();

    // move the first stereocenter's wedge from the C-F bond to the bond
    // between the two stereocenters. (The Sketcher replaces a bond whenever
    // it's edited, which discards the properties of the original bond.)
    f_bond->setBondDir(RDKit::Bond::BondDir::NONE);
    f_bond->clearProp(_MolFileBondCfg);
    auto moved_bond = mol->getBondWithIdx(2);
    moved_bond->clearProp(_MolFileBondCfg);
    RDKit::Chirality::wedgeBond(moved_bond, moved_bond->getBeginAtomIdx(),
                                &mol->getConformer());
    auto moved_dir = moved_bond->getBondDir();
    BOOST_REQUIRE(rdkit_extensions::is_wedge_or_dash(*moved_bond));
    update_molecule_on_change(*mol);

    auto pickle = rdkit_extensions::to_string(
        *mol, rdkit_extensions::Format::RDMOL_BINARY_BASE64);
    auto pasted_mol = rdkit_extensions::to_rdkit(
        pickle, rdkit_extensions::Format::RDMOL_BINARY_BASE64);
    prepare_mol(*pasted_mol);
    BOOST_TEST(pasted_mol->getBondWithIdx(2)->getBondDir() == moved_dir);
    BOOST_TEST(pasted_mol->getBondWithIdx(1)->getBondDir() ==
               RDKit::Bond::BondDir::NONE);
    BOOST_TEST(pasted_mol->getBondWithIdx(3)->getBondDir() ==
               RDKit::Bond::BondDir::BEGINWEDGE);
    BOOST_TEST(count_wedges(*pasted_mol) == 2);

    update_molecule_on_change(*pasted_mol);
    BOOST_TEST(count_wedges(*pasted_mol) == 2);
    BOOST_TEST(pasted_mol->getAtomWithIdx(1)->getChiralTag() ==
               first_input_chirality);
    BOOST_TEST(pasted_mol->getAtomWithIdx(3)->getChiralTag() ==
               second_input_chirality);
}

// An E double bond between atoms 4 and 5. The only heavy atom substituent on
// atom 5 is the cyclopropyl ring, which is attached via atom 6.
static const std::string E_STYRYL_CYCLOPROPANE = "C1=CC=C(/C=C/C2CC2)C=C1";
static const unsigned int DOUBLE_BOND_ATOM_IDX = 5;
static const unsigned int RING_ATOM_IDX = 6;

/**
 * @return E_STYRYL_CYCLOPROPANE, prepared the same way as if it were pasted
 * into the Sketcher
 */
static boost::shared_ptr<RDKit::RWMol> get_e_styryl_cyclopropane()
{
    auto mol = get_prepared_mol_from_smiles(E_STYRYL_CYCLOPROPANE);
    BOOST_REQUIRE(mol != nullptr);
    update_molecule_on_change(*mol);
    return mol;
}

/**
 * Replace a bond with a single bond with the specified direction, the same way
 * that the Sketcher does when a bond tool is used on an existing bond (see
 * MolModel::mutateBondCommandFunc and MolModel::flipBondCommandFunc), and then
 * update the molecule.
 * @param mol The molecule to modify
 * @param begin_atom_idx The index of the atom that the new bond should start at
 * @param end_atom_idx The index of the atom that the new bond should end at
 * @param bond_dir The direction for the new bond
 */
static void replace_with_single_bond(RDKit::RWMol& mol,
                                     const unsigned int begin_atom_idx,
                                     const unsigned int end_atom_idx,
                                     const RDKit::Bond::BondDir bond_dir)
{
    auto bond_idx =
        mol.getBondBetweenAtoms(begin_atom_idx, end_atom_idx)->getIdx();
    RDKit::Bond new_bond(RDKit::Bond::SINGLE);
    new_bond.setBondDir(bond_dir);
    mol.replaceBond(bond_idx, &new_bond);
    auto bond = mol.getBondWithIdx(bond_idx);
    if (bond->getBeginAtomIdx() != begin_atom_idx) {
        bond->setEndAtomIdx(bond->getBeginAtomIdx());
        bond->setBeginAtomIdx(begin_atom_idx);
    }
    update_molecule_on_change(mol);
}

/**
 * Make sure that the double bond of E_STYRYL_CYCLOPROPANE has the specified
 * stereochemistry and CIP label, that it has a stereo annotation (which is
 * what the Sketcher displays) if and only if it has a CIP label, and that it
 * isn't drawn as a crossed bond
 */
static void check_double_bond_stereo(const RDKit::ROMol& mol,
                                     const RDKit::Bond::BondStereo exp_stereo,
                                     const std::optional<std::string>& exp_cip)
{
    auto bond =
        mol.getBondBetweenAtoms(DOUBLE_BOND_ATOM_IDX - 1, DOUBLE_BOND_ATOM_IDX);
    BOOST_TEST(bond->getStereo() == exp_stereo);
    BOOST_TEST(bond->getBondDir() != RDKit::Bond::BondDir::EITHERDOUBLE);
    std::string cip;
    if (bond->getPropIfPresent(RDKit::common_properties::_CIPCode, cip)) {
        BOOST_TEST(exp_cip.has_value());
        BOOST_TEST(cip == exp_cip.value_or(""));
    } else {
        BOOST_TEST(!exp_cip.has_value());
    }
    BOOST_TEST(bond->hasProp(RDKit::common_properties::bondNote) ==
               exp_cip.has_value());
}

/**
 * Wedging or dashing the bond between a double bond and its only heavy atom
 * substituent on one end must not remove the double bond's E/Z
 * stereochemistry. This applies regardless of which end of the bond the wedge
 * or dash starts at.
 */
BOOST_DATA_TEST_CASE(test_wedge_next_to_double_bond_keeps_double_bond_stereo,
                     bdata::make({RDKit::Bond::BondDir::BEGINWEDGE,
                                  RDKit::Bond::BondDir::BEGINDASH}) *
                         bdata::make({true, false}),
                     bond_dir, wedge_starts_at_double_bond)
{
    auto mol = get_e_styryl_cyclopropane();
    check_double_bond_stereo(*mol, RDKit::Bond::BondStereo::STEREOTRANS, "E");

    auto [begin_idx, end_idx] =
        wedge_starts_at_double_bond
            ? std::pair{DOUBLE_BOND_ATOM_IDX, RING_ATOM_IDX}
            : std::pair{RING_ATOM_IDX, DOUBLE_BOND_ATOM_IDX};
    replace_with_single_bond(*mol, begin_idx, end_idx, bond_dir);
    check_double_bond_stereo(*mol, RDKit::Bond::BondStereo::STEREOTRANS, "E");
    // the wedge or dash must still be there
    auto bond = mol->getBondBetweenAtoms(begin_idx, end_idx);
    BOOST_TEST(bond->getBondDir() == bond_dir);
    BOOST_TEST(bond->getBeginAtomIdx() == begin_idx);

    // and none of this should change on further updates
    update_molecule_on_change(*mol);
    check_double_bond_stereo(*mol, RDKit::Bond::BondStereo::STEREOTRANS, "E");
    BOOST_TEST(bond->getBondDir() == bond_dir);
}

/**
 * A wavy bond next to a double bond means that the double bond's
 * stereochemistry is unknown, so the double bond must not get an E/Z label.
 * The double bond must not be turned into a crossed bond, though, since that
 * would remain after the wavy bond is removed. This applies regardless of which
 * end of the bond the wavy bond starts at.
 */
BOOST_DATA_TEST_CASE(test_wavy_bond_next_to_double_bond_removes_ez_label,
                     bdata::make({true, false}), wavy_starts_at_double_bond)
{
    auto mol = get_e_styryl_cyclopropane();
    auto [begin_idx, end_idx] =
        wavy_starts_at_double_bond
            ? std::pair{DOUBLE_BOND_ATOM_IDX, RING_ATOM_IDX}
            : std::pair{RING_ATOM_IDX, DOUBLE_BOND_ATOM_IDX};
    replace_with_single_bond(*mol, begin_idx, end_idx,
                             RDKit::Bond::BondDir::UNKNOWN);
    check_double_bond_stereo(*mol, RDKit::Bond::BondStereo::STEREOANY,
                             std::nullopt);
    auto bond = mol->getBondBetweenAtoms(begin_idx, end_idx);
    BOOST_TEST(bond->getBondDir() == RDKit::Bond::BondDir::UNKNOWN);

    // make sure nothing changes when the molecule is edited elsewhere
    update_molecule_on_change(*mol);
    check_double_bond_stereo(*mol, RDKit::Bond::BondStereo::STEREOANY,
                             std::nullopt);
    BOOST_TEST(bond->getBondDir() == RDKit::Bond::BondDir::UNKNOWN);

    // removing the wavy bond should restore the E/Z stereochemistry
    replace_with_single_bond(*mol, begin_idx, end_idx,
                             RDKit::Bond::BondDir::NONE);
    check_double_bond_stereo(*mol, RDKit::Bond::BondStereo::STEREOTRANS, "E");
}

/**
 * @return a V2000 molblock for but-2-ene with a wavy bond between atoms 1 and 2
 * (indices 0 and 1), which is next to the double bond
 * @param wavy_starts_at_double_bond Whether the wavy bond should start at the
 * double bond atom (instead of ending there)
 */
static std::string get_butene_with_wavy_bond(bool wavy_starts_at_double_bond)
{
    std::string wavy_bond =
        wavy_starts_at_double_bond ? "  2  1  1  4" : "  1  2  1  4";
    return R"(
     RDKit          2D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
)" + wavy_bond +
           R"(
  2  3  2  0
  3  4  1  0
M  END
)";
}

/**
 * RDKit's molblock parser gives a double bond next to a wavy bond STEREOANY,
 * which is the same stereo as a crossed double bond. Make sure that this
 * double bond isn't turned into a crossed bond when the molblock is imported.
 */
BOOST_DATA_TEST_CASE(test_import_wavy_bond_next_to_double_bond,
                     bdata::make({true, false}), wavy_starts_at_double_bond)
{
    auto mol = rdkit_extensions::to_rdkit(
        get_butene_with_wavy_bond(wavy_starts_at_double_bond),
        rdkit_extensions::Format::MDL_MOLV2000);
    prepare_mol(*mol);
    update_molecule_on_change(*mol);
    // make sure nothing changes when the molecule is edited
    update_molecule_on_change(*mol);

    auto double_bond = mol->getBondBetweenAtoms(1, 2);
    BOOST_TEST(
        (double_bond->getStereo() == RDKit::Bond::BondStereo::STEREOANY ||
         double_bond->getStereo() == RDKit::Bond::BondStereo::STEREONONE));
    BOOST_TEST(double_bond->getBondDir() != RDKit::Bond::BondDir::EITHERDOUBLE);
    BOOST_TEST(!double_bond->hasProp(RDKit::common_properties::_CIPCode));
    BOOST_TEST(mol->getBondBetweenAtoms(0, 1)->getBondDir() ==
               RDKit::Bond::BondDir::UNKNOWN);
}

// A molecule with both a stereo double bond (atoms 6 and 7) and an
// atropisomeric bond (atoms 7 and 8), where the atropisomer is defined by the
// wedge on the bond from atom 8 to atom 3. (From RDKit's
// atropisomers/atropWedgeTest.sdf test file.)
static const std::string ATROPISOMER_NEXT_TO_DOUBLE_BOND = R"(
  Mrv2311 04022414362D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 16 16 0 0 1
M  V30 BEGIN ATOM
M  V30 1 C -8.6774 -0.1716 0 0
M  V30 2 C -8.6774 -1.7116 0 0
M  V30 3 C -7.3437 -2.4816 0 0
M  V30 4 C -6.01 -1.7116 0 0
M  V30 5 C -7.3437 0.5984 0 0
M  V30 6 C -3.3427 -1.7116 0 0
M  V30 7 C -3.3427 -0.1716 0 0
M  V30 8 C -4.6764 0.5984 0 0
M  V30 9 N -6.01 -0.1716 0 0 CFG=1
M  V30 10 O -7.3437 2.1384 0 0
M  V30 11 C -4.6764 2.1384 0 0
M  V30 12 Br -3.3427 2.9084 0 0
M  V30 13 Cl -6.01 2.9084 0 0
M  V30 14 C -2.009 0.5984 0 0
M  V30 15 O -4.6763 -2.4816 0 0
M  V30 16 C -2.3735 -2.9084 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 3 4
M  V30 4 1 9 4 CFG=1
M  V30 5 1 9 5
M  V30 6 1 5 1
M  V30 7 1 6 7
M  V30 8 2 7 8
M  V30 9 1 8 9
M  V30 10 2 5 10
M  V30 11 1 8 11
M  V30 12 1 11 13
M  V30 13 1 7 14
M  V30 14 2 4 15
M  V30 15 1 16 6
M  V30 16 1 11 12
M  V30 END BOND
M  V30 END CTAB
M  END
)";

/**
 * Preserve both the atropisomer and the double bond stereo, including when
 * the wedge defining the atropisomer is itself next to the double bond.
 */
BOOST_DATA_TEST_CASE(test_atropisomer_next_to_stereo_double_bond,
                     bdata::make({false, true}), wedge_next_to_double_bond)
{
    auto mol =
        rdkit_extensions::to_rdkit(ATROPISOMER_NEXT_TO_DOUBLE_BOND,
                                   rdkit_extensions::Format::MDL_MOLV3000);
    prepare_mol(*mol);
    auto wedge_bond = mol->getBondBetweenAtoms(8, 3);
    if (wedge_next_to_double_bond) {
        wedge_bond->setBondDir(RDKit::Bond::BondDir::NONE);
        wedge_bond = mol->getBondBetweenAtoms(7, 10);
        wedge_bond->setBondDir(RDKit::Bond::BondDir::BEGINWEDGE);
    }
    update_molecule_on_change(*mol);

    auto atrop_bond = mol->getBondBetweenAtoms(7, 8);
    BOOST_TEST(
        (atrop_bond->getStereo() == RDKit::Bond::BondStereo::STEREOATROPCW ||
         atrop_bond->getStereo() == RDKit::Bond::BondStereo::STEREOATROPCCW));
    auto double_bond = mol->getBondBetweenAtoms(6, 7);
    BOOST_TEST(
        (double_bond->getStereo() == RDKit::Bond::BondStereo::STEREOCIS ||
         double_bond->getStereo() == RDKit::Bond::BondStereo::STEREOTRANS));
    BOOST_TEST(wedge_bond->getBondDir() == RDKit::Bond::BondDir::BEGINWEDGE);
}

/**
 * Wedging or dashing the bond between a double bond and its only heavy atom
 * substituent on one end must not remove the double bond's E/Z
 * stereochemistry, even when the molecule also has an atropisomer. All wedges
 * and dashes are restored before assignStereochemistry() is called so that it
 * can redetect the atropisomer, so this makes sure that the double bond
 * stereochemistry isn't then lost. This applies regardless of which end of the
 * bond the wedge or dash starts at.
 */
BOOST_DATA_TEST_CASE(test_wedged_double_bond_substituent_with_atropisomer,
                     bdata::make({RDKit::Bond::BondDir::BEGINWEDGE,
                                  RDKit::Bond::BondDir::BEGINDASH}) *
                         bdata::make({true, false}),
                     bond_dir, wedge_starts_at_double_bond)
{
    auto mol =
        rdkit_extensions::to_rdkit(ATROPISOMER_NEXT_TO_DOUBLE_BOND,
                                   rdkit_extensions::Format::MDL_MOLV3000);
    // Remove the methyl group from atom 6 of the double bond, which leaves atom
    // 5 as that end's only heavy atom substituent. No other atom indices that
    // this test uses are affected.
    mol->removeAtom(13u);
    prepare_mol(*mol);
    update_molecule_on_change(*mol);

    const unsigned int double_bond_atom_idx = 6;
    const unsigned int substituent_atom_idx = 5;
    auto double_bond = mol->getBondBetweenAtoms(double_bond_atom_idx, 7);
    auto exp_double_bond_stereo = double_bond->getStereo();
    BOOST_REQUIRE(
        (exp_double_bond_stereo == RDKit::Bond::BondStereo::STEREOCIS ||
         exp_double_bond_stereo == RDKit::Bond::BondStereo::STEREOTRANS));
    auto atrop_bond = mol->getBondBetweenAtoms(7, 8);
    auto exp_atrop_stereo = atrop_bond->getStereo();
    BOOST_REQUIRE(
        (exp_atrop_stereo == RDKit::Bond::BondStereo::STEREOATROPCW ||
         exp_atrop_stereo == RDKit::Bond::BondStereo::STEREOATROPCCW));
    auto atrop_wedge_bond = mol->getBondBetweenAtoms(8, 3);
    BOOST_REQUIRE(atrop_wedge_bond->getBondDir() ==
                  RDKit::Bond::BondDir::BEGINWEDGE);

    auto [begin_idx, end_idx] =
        wedge_starts_at_double_bond
            ? std::pair{double_bond_atom_idx, substituent_atom_idx}
            : std::pair{substituent_atom_idx, double_bond_atom_idx};
    replace_with_single_bond(*mol, begin_idx, end_idx, bond_dir);

    // check the stereochemistry, then make sure that none of it changes on a
    // further update
    for (bool updated_again : {false, true}) {
        BOOST_TEST_CONTEXT("updated again: " << updated_again)
        {
            if (updated_again) {
                update_molecule_on_change(*mol);
            }
            BOOST_TEST(double_bond->getStereo() == exp_double_bond_stereo);
            BOOST_TEST(atrop_bond->getStereo() == exp_atrop_stereo);
            BOOST_TEST(atrop_wedge_bond->getBondDir() ==
                       RDKit::Bond::BondDir::BEGINWEDGE);
            auto wedge_bond = mol->getBondBetweenAtoms(begin_idx, end_idx);
            BOOST_TEST(wedge_bond->getBondDir() == bond_dir);
            BOOST_TEST(wedge_bond->getBeginAtomIdx() == begin_idx);
        }
    }
}

/**
 * get_prepared_mol_from_smiles() keeps a monomer SMILES as-is, including its
 * capping atoms and their atom-map numbers, and gives it 2D coordinates. It
 * returns nullptr rather than throwing for SMILES it can't parse.
 */
BOOST_AUTO_TEST_CASE(test_get_prepared_mol_from_smiles)
{
    auto mol = get_prepared_mol_from_smiles(
        "C[C@H](N[H:1])C(=O)[OH:2] |atomProp:1.pdbName. CA |");
    BOOST_REQUIRE(mol != nullptr);
    BOOST_TEST(mol->getNumAtoms() == 7);
    std::vector<int> map_numbers;
    for (const auto* atom : mol->atoms()) {
        if (atom->getAtomMapNum() != 0) {
            map_numbers.push_back(atom->getAtomMapNum());
        }
    }
    BOOST_TEST(map_numbers == (std::vector<int>{1, 2}),
               boost::test_tools::per_element());
    BOOST_TEST(mol->getNumConformers() == 1);
    BOOST_TEST(!mol->getConformer().is3D());

    for (const auto* bad_smiles : {"C1CC", "not a SMILES", "C(C"}) {
        BOOST_TEST_CONTEXT(bad_smiles)
        {
            BOOST_TEST(get_prepared_mol_from_smiles(bad_smiles) == nullptr);
        }
    }
}

} // namespace sketcher
} // namespace schrodinger
