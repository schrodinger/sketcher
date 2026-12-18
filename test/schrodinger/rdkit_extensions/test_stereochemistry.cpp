/* -------------------------------------------------------------------------
 * Tests schrodinger::rdkit_extensions stereochemistry functions
 *
 * Copyright Schrodinger LLC, All Rights Reserved.
 --------------------------------------------------------------------------- */

#define BOOST_TEST_MODULE rdkit_extensions_stereochemistry

#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <boost/shared_ptr.hpp>
#include <boost/test/unit_test.hpp>

#include <rdkit/Geometry/point.h>
#include <rdkit/GraphMol/Bond.h>
#include <rdkit/GraphMol/Chirality.h>
#include <rdkit/GraphMol/Depictor/RDDepictor.h>
#include <rdkit/GraphMol/FileParsers/MolFileStereochem.h>
#include <rdkit/GraphMol/MolOps.h>
#include <rdkit/GraphMol/RWMol.h>
#include <rdkit/GraphMol/SmilesParse/SmartsWrite.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/Substruct/SubstructMatch.h>

#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/coord_utils.h"
#include "schrodinger/rdkit_extensions/stereochemistry.h"

BOOST_TEST_DONT_PRINT_LOG_VALUE(RDKit::Bond::BondDir)

using namespace schrodinger::rdkit_extensions;
using RDKit::Bond;

namespace
{

// The shared core of all the molecules below: the stereocenter, F, the methyl
// group and the phenyl ring. The atoms are in that order.
const std::string CORE_SMARTS = "[#6](-[#9])(-[#6])-c1ccccc1";
const std::string TEMPLATE_SMILES = "C[C@H](F)c1ccccc1";
constexpr unsigned int TEMPLATE_CENTER = 1;
constexpr unsigned int TEMPLATE_METHYL_BOND = 0;
constexpr unsigned int TEMPLATE_F_BOND = 1;

boost::shared_ptr<RDKit::RWMol> make_mol(const std::string& smiles)
{
    return to_rdkit(smiles, Format::SMILES);
}

/**
 * Make a template with 2D coordinates and a single wedge or dash on the
 * specified bond, which must start at the stereocenter
 */
boost::shared_ptr<RDKit::RWMol> make_template(const unsigned int wedge_bond_idx)
{
    auto tmpl = make_mol(TEMPLATE_SMILES);
    compute2DCoords(*tmpl);
    RDKit::Chirality::wedgeBond(tmpl->getBondWithIdx(wedge_bond_idx),
                                TEMPLATE_CENTER, &tmpl->getConformer());
    BOOST_REQUIRE(is_wedge_or_dash(*tmpl->getBondWithIdx(wedge_bond_idx)));
    return tmpl;
}

/**
 * @return (template atom, mol atom) pairs for the shared core
 */
std::pair<std::vector<unsigned int>, std::vector<unsigned int>>
get_core_mapping(const RDKit::ROMol& tmpl, const RDKit::ROMol& mol)
{
    std::unique_ptr<RDKit::ROMol> query(RDKit::SmartsToMol(CORE_SMARTS));
    RDKit::MatchVectType tmpl_match, mol_match;
    BOOST_REQUIRE(RDKit::SubstructMatch(tmpl, *query, tmpl_match));
    BOOST_REQUIRE(RDKit::SubstructMatch(mol, *query, mol_match));
    std::vector<unsigned int> tmpl_idcs, mol_idcs;
    for (size_t i = 0; i < tmpl_match.size(); ++i) {
        tmpl_idcs.push_back(tmpl_match[i].second);
        mol_idcs.push_back(mol_match[i].second);
    }
    return {tmpl_idcs, mol_idcs};
}

/**
 * Make a molecule with 2D coordinates aligned to the template
 */
boost::shared_ptr<RDKit::RWMol> make_aligned_mol(const std::string& smiles,
                                                 const RDKit::ROMol& tmpl)
{
    auto mol = make_mol(smiles);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(tmpl, *mol);
    RDKit::MatchVectType match;
    for (size_t i = 0; i < tmpl_idcs.size(); ++i) {
        match.emplace_back(tmpl_idcs[i], mol_idcs[i]);
    }
    RDDepict::generateDepictionMatching2DStructure(*mol, tmpl, match);
    return mol;
}

std::vector<RDKit::Atom::ChiralType> get_chiral_tags(const RDKit::ROMol& mol)
{
    std::vector<RDKit::Atom::ChiralType> tags;
    for (auto atom : mol.atoms()) {
        tags.push_back(atom->getChiralTag());
    }
    return tags;
}

/**
 * @return the wedged and dashed bond indices
 */
std::vector<unsigned int> get_wedged_bond_idcs(const RDKit::ROMol& mol)
{
    std::vector<unsigned int> idcs;
    for (auto bond : mol.bonds()) {
        if (is_wedge_or_dash(*bond)) {
            idcs.push_back(bond->getIdx());
        }
    }
    return idcs;
}

/**
 * Make sure that the wedges and dashes of the molecule describe the same
 * chirality as the molecule's chiral tags
 */
void check_wedges_match_chiral_tags(const RDKit::ROMol& mol)
{
    RDKit::RWMol copy(mol);
    for (auto atom : copy.atoms()) {
        atom->setChiralTag(RDKit::Atom::CHI_UNSPECIFIED);
    }
    RDKit::MolOps::assignChiralTypesFromBondDirs(copy, -1, true);
    BOOST_TEST((get_chiral_tags(copy) == get_chiral_tags(mol)));
}

/**
 * @return a mapping with the mol index at each template atom's position, and -1
 * for unmapped template atoms
 */
std::vector<int> to_mapping(const RDKit::ROMol& tmpl,
                            const std::vector<unsigned int>& tmpl_idcs,
                            const std::vector<unsigned int>& mol_idcs)
{
    std::vector<int> mapping(tmpl.getNumAtoms(), -1);
    for (size_t i = 0; i < tmpl_idcs.size(); ++i) {
        mapping[tmpl_idcs[i]] = mol_idcs[i];
    }
    return mapping;
}

/**
 * Copy wedges onto the mol and check that the chiral tags are unchanged and
 * that the wedges agree with them
 */
void copy_and_check_stereo(RDKit::RWMol& mol, const RDKit::ROMol& tmpl,
                           const std::vector<unsigned int>& tmpl_idcs,
                           const std::vector<unsigned int>& mol_idcs)
{
    auto tags_before = get_chiral_tags(mol);
    auto num_bonds = mol.getNumBonds();
    copyWedgesFromMapping(mol, tmpl, to_mapping(tmpl, tmpl_idcs, mol_idcs));
    BOOST_TEST((get_chiral_tags(mol) == tags_before));
    BOOST_TEST(mol.getNumBonds() == num_bonds);
    check_wedges_match_chiral_tags(mol);
}

} // namespace

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_same_configuration)
{
    for (auto template_bond_idx : {TEMPLATE_METHYL_BOND, TEMPLATE_F_BOND}) {
        auto tmpl = make_template(template_bond_idx);
        auto mol = make_aligned_mol("C[C@H](F)c1ccc(OC)cc1", *tmpl);
        auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);
        copy_and_check_stereo(*mol, *tmpl, tmpl_idcs, mol_idcs);

        // the mol's bond indices for the shared core match the template's
        auto tmpl_bond = tmpl->getBondWithIdx(template_bond_idx);
        auto mol_bond = mol->getBondWithIdx(template_bond_idx);
        BOOST_TEST(get_wedged_bond_idcs(*mol) ==
                   std::vector<unsigned int>{template_bond_idx});
        BOOST_TEST(mol_bond->getBeginAtomIdx() == TEMPLATE_CENTER);
        BOOST_TEST(mol_bond->getBondDir() == tmpl_bond->getBondDir());
    }
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_inverted_center)
{
    auto tmpl = make_template(TEMPLATE_F_BOND);
    auto mol = make_aligned_mol("C[C@@H](F)c1ccc(OC)cc1", *tmpl);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);
    copy_and_check_stereo(*mol, *tmpl, tmpl_idcs, mol_idcs);

    // same bond, but with the opposite direction
    BOOST_TEST(get_wedged_bond_idcs(*mol) ==
               std::vector<unsigned int>{TEMPLATE_F_BOND});
    auto tmpl_dir = tmpl->getBondWithIdx(TEMPLATE_F_BOND)->getBondDir();
    auto mol_dir = mol->getBondWithIdx(TEMPLATE_F_BOND)->getBondDir();
    BOOST_TEST(mol_dir != tmpl_dir);
    BOOST_TEST(is_wedge_or_dash(*mol->getBondWithIdx(TEMPLATE_F_BOND)));
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_reverses_bond_in_place)
{
    auto tmpl = make_template(TEMPLATE_F_BOND);
    // here, the stereocenter is the end atom of the center-F bond. This has the
    // same configuration as the template.
    auto mol = make_aligned_mol("F[C@@H](C)c1ccc(OC)cc1", *tmpl);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);

    constexpr unsigned int center_idx = 1;
    constexpr unsigned int f_idx = 0;
    constexpr unsigned int f_bond_idx = 0;
    auto num_bonds = mol->getNumBonds();
    auto bond = mol->getBondWithIdx(f_bond_idx);
    BOOST_REQUIRE_EQUAL(bond->getBeginAtomIdx(), f_idx);
    BOOST_REQUIRE_EQUAL(bond->getEndAtomIdx(), center_idx);

    std::vector<std::pair<unsigned int, unsigned int>> bond_atoms_before;
    for (auto b : mol->bonds()) {
        bond_atoms_before.emplace_back(
            std::min(b->getBeginAtomIdx(), b->getEndAtomIdx()),
            std::max(b->getBeginAtomIdx(), b->getEndAtomIdx()));
    }

    copy_and_check_stereo(*mol, *tmpl, tmpl_idcs, mol_idcs);

    BOOST_TEST(mol->getNumBonds() == num_bonds);
    for (auto b : mol->bonds()) {
        std::pair<unsigned int, unsigned int> atoms(
            std::min(b->getBeginAtomIdx(), b->getEndAtomIdx()),
            std::max(b->getBeginAtomIdx(), b->getEndAtomIdx()));
        BOOST_TEST((atoms == bond_atoms_before[b->getIdx()]));
    }
    BOOST_TEST(get_wedged_bond_idcs(*mol) ==
               std::vector<unsigned int>{f_bond_idx});
    BOOST_TEST(bond->getBeginAtomIdx() == center_idx);
    BOOST_TEST(bond->getEndAtomIdx() == f_idx);
    BOOST_TEST(bond->getBondDir() ==
               tmpl->getBondWithIdx(TEMPLATE_F_BOND)->getBondDir());
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_unmapped_wedge_partner)
{
    auto tmpl = make_template(TEMPLATE_F_BOND);
    auto mol = make_aligned_mol("C[C@H](F)c1ccc(OC)cc1", *tmpl);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);
    // drop the fluorine (query atom 1) from the mapping
    tmpl_idcs.erase(tmpl_idcs.begin() + 1);
    mol_idcs.erase(mol_idcs.begin() + 1);
    BOOST_REQUIRE_NO_THROW(
        copy_and_check_stereo(*mol, *tmpl, tmpl_idcs, mol_idcs));

    // nothing was copied, but the center still got wedged
    auto wedged = get_wedged_bond_idcs(*mol);
    BOOST_REQUIRE_EQUAL(wedged.size(), 1);
    BOOST_TEST(mol->getBondWithIdx(wedged[0])->getBeginAtomIdx() ==
               TEMPLATE_CENTER);
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_extra_stereocenter)
{
    auto tmpl = make_template(TEMPLATE_F_BOND);
    auto mol = make_aligned_mol("C[C@H](F)c1ccc([C@@H](Cl)CC)cc1", *tmpl);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);
    copy_and_check_stereo(*mol, *tmpl, tmpl_idcs, mol_idcs);

    // the mapped center copies the template's wedge
    auto wedged = get_wedged_bond_idcs(*mol);
    BOOST_REQUIRE_EQUAL(wedged.size(), 2);
    auto f_bond = mol->getBondWithIdx(TEMPLATE_F_BOND);
    BOOST_TEST(is_wedge_or_dash(*f_bond));
    BOOST_TEST(f_bond->getBondDir() ==
               tmpl->getBondWithIdx(TEMPLATE_F_BOND)->getBondDir());

    // the other center got its own wedge
    for (auto idx : wedged) {
        auto begin_atom = mol->getBondWithIdx(idx)->getBeginAtom();
        BOOST_TEST(
            (begin_atom->getChiralTag() == RDKit::Atom::CHI_TETRAHEDRAL_CW ||
             begin_atom->getChiralTag() == RDKit::Atom::CHI_TETRAHEDRAL_CCW));
    }
    BOOST_TEST(mol->getBondWithIdx(wedged[0])->getBeginAtomIdx() !=
               mol->getBondWithIdx(wedged[1])->getBeginAtomIdx());
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_adjacent_stereocenters)
{
    // Two bonded stereocenters (atoms 1 and 3). Bond 2 joins them, and bond 3
    // joins the second center to the chlorine (atom 4).
    const std::string smiles = "C[C@H](F)[C@@H](Cl)c1ccccc1";
    constexpr unsigned int first_center = 1;
    constexpr unsigned int second_center = 3;
    constexpr unsigned int chlorine = 4;
    constexpr unsigned int center_center_bond = 2;
    constexpr unsigned int chlorine_bond = 3;

    // The first center is wedged on the bond to the second center, which a
    // second wedge must still be able to describe.
    auto tmpl = make_mol(smiles);
    compute2DCoords(*tmpl);
    RDKit::Chirality::wedgeBond(tmpl->getBondWithIdx(center_center_bond),
                                first_center, &tmpl->getConformer());
    RDKit::Chirality::wedgeBond(tmpl->getBondWithIdx(chlorine_bond),
                                second_center, &tmpl->getConformer());
    BOOST_REQUIRE(
        (get_wedged_bond_idcs(*tmpl) ==
         std::vector<unsigned int>{center_center_bond, chlorine_bond}));

    for (bool map_chlorine : {true, false}) {
        BOOST_TEST_CONTEXT("map_chlorine=" << map_chlorine)
        {
            auto mol = make_mol(smiles);
            std::vector<unsigned int> idcs;
            RDKit::MatchVectType match;
            for (unsigned int i = 0; i < mol->getNumAtoms(); ++i) {
                if (map_chlorine || i != chlorine) {
                    idcs.push_back(i);
                    match.emplace_back(i, i);
                }
            }
            RDDepict::generateDepictionMatching2DStructure(*mol, *tmpl, match);
            copy_and_check_stereo(*mol, *tmpl, idcs, idcs);

            // the center-center wedge is copied as is
            auto bond = mol->getBondWithIdx(center_center_bond);
            BOOST_TEST(bond->getBeginAtomIdx() == first_center);
            BOOST_TEST(bond->getBondDir() ==
                       tmpl->getBondWithIdx(center_center_bond)->getBondDir());

            // the second center still begins a wedge of its own, whether or
            // not its template wedge could be copied
            auto wedged = get_wedged_bond_idcs(*mol);
            BOOST_REQUIRE_EQUAL(wedged.size(), 2);
            BOOST_TEST(mol->getBondWithIdx(wedged[1])->getBeginAtomIdx() ==
                       second_center);
            if (map_chlorine) {
                BOOST_TEST(wedged[1] == chlorine_bond);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_clears_stale_wedges)
{
    auto tmpl = make_template(TEMPLATE_F_BOND);
    auto mol = make_aligned_mol("C[C@H](F)c1ccc(OC)cc1", *tmpl);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);

    auto stale_bond = mol->getBondWithIdx(TEMPLATE_METHYL_BOND);
    stale_bond->setBondDir(Bond::BEGINWEDGE);
    stale_bond->setProp(RDKit::common_properties::_MolFileBondCfg, 1);
    stale_bond->setProp(RDKit::common_properties::_MolFileBondStereo, 1);
    copy_and_check_stereo(*mol, *tmpl, tmpl_idcs, mol_idcs);

    BOOST_TEST(get_wedged_bond_idcs(*mol) ==
               std::vector<unsigned int>{TEMPLATE_F_BOND});
    BOOST_TEST(stale_bond->getBondDir() == Bond::NONE);
    BOOST_TEST(!stale_bond->hasProp(RDKit::common_properties::_MolFileBondCfg));
    BOOST_TEST(
        !stale_bond->hasProp(RDKit::common_properties::_MolFileBondStereo));
}

BOOST_AUTO_TEST_CASE(test_copyWedgesFromMapping_invalid_input)
{
    auto tmpl = make_template(TEMPLATE_F_BOND);
    auto mol = make_aligned_mol("C[C@H](F)c1ccc(OC)cc1", *tmpl);
    auto [tmpl_idcs, mol_idcs] = get_core_mapping(*tmpl, *mol);
    auto mapping = to_mapping(*tmpl, tmpl_idcs, mol_idcs);

    // wrong length
    auto short_mapping = mapping;
    short_mapping.pop_back();
    BOOST_CHECK_THROW(copyWedgesFromMapping(*mol, *tmpl, short_mapping),
                      std::invalid_argument);

    // out-of-range indices, e.g. from a mapping built for a different
    // molecule. The mol must not be modified, so an existing wedge must
    // survive.
    mol->getBondWithIdx(TEMPLATE_METHYL_BOND)->setBondDir(Bond::BEGINWEDGE);
    auto bad_mapping = mapping;
    bad_mapping[TEMPLATE_CENTER] = mol->getNumAtoms();
    BOOST_CHECK_THROW(copyWedgesFromMapping(*mol, *tmpl, bad_mapping),
                      std::invalid_argument);
    BOOST_TEST(get_wedged_bond_idcs(*mol) ==
               std::vector<unsigned int>{TEMPLATE_METHYL_BOND});

    // no coordinates
    auto no_coords_mol = make_mol("C[C@H](F)c1ccc(OC)cc1");
    BOOST_CHECK_THROW(copyWedgesFromMapping(*no_coords_mol, *tmpl, mapping),
                      std::invalid_argument);
    auto no_coords_tmpl = make_mol(TEMPLATE_SMILES);
    BOOST_CHECK_THROW(copyWedgesFromMapping(*mol, *no_coords_tmpl, mapping),
                      std::invalid_argument);

    // 3D coordinates
    auto mol_3d = make_aligned_mol("C[C@H](F)c1ccc(OC)cc1", *tmpl);
    mol_3d->getConformer().set3D(true);
    BOOST_CHECK_THROW(copyWedgesFromMapping(*mol_3d, *tmpl, mapping),
                      std::invalid_argument);
    auto tmpl_3d = make_template(TEMPLATE_F_BOND);
    tmpl_3d->getConformer().set3D(true);
    BOOST_CHECK_THROW(copyWedgesFromMapping(*mol, *tmpl_3d, mapping),
                      std::invalid_argument);
}
