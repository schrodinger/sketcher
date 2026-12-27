/* -------------------------------------------------------------------------
 * Tests class schrodinger::rdkit_extensions:: mol ops
 *
 * Copyright Schrodinger LLC, All Rights Reserved.
 --------------------------------------------------------------------------- */

#define BOOST_TEST_MODULE rdkit_extensions_molops

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include <iostream>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include <rdkit/GraphMol/QueryBond.h>
#include <rdkit/GraphMol/QueryOps.h>
#include <rdkit/GraphMol/RDKitBase.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/SmilesParse/SmilesWrite.h>
#include <rdkit/GraphMol/SubstanceGroup.h>

#include "test_common.h"
#include "schrodinger/rdkit_extensions/atomistic_conversions.h"
#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/coord_utils.h"
#include "schrodinger/rdkit_extensions/helm/to_rdkit.h"
#include "schrodinger/rdkit_extensions/helm/to_string.h"
#include "schrodinger/rdkit_extensions/molops.h"

using boost::test_tools::per_element;

using schrodinger::rdkit_extensions::ExtractMolFragment;
using schrodinger::rdkit_extensions::Format;
using schrodinger::rdkit_extensions::get_aromatic_heteroatom_h_balance;
using schrodinger::rdkit_extensions::make_redundant_h_counts_implicit;
using schrodinger::rdkit_extensions::release_h_count_causing_valence_violation;
using schrodinger::rdkit_extensions::removeHs;
using schrodinger::rdkit_extensions::restore_aromatic_heteroatom_h_count;
using schrodinger::rdkit_extensions::to_rdkit;

namespace
{
struct CombineMonomericMolsTestData {
    std::string mol1;
    std::string mol2;
    std::string expected;
};
} // namespace

namespace std
{

std::ostream& operator<<(std::ostream& os,
                         const ::CombineMonomericMolsTestData& data)
{
    os << "mol1=" << data.mol1 << " mol2=" << data.mol2
       << " expected=" << data.expected;
    return os;
}
} // namespace std

BOOST_AUTO_TEST_CASE(test_partial_removeHs)
{
    auto ps = RDKit::SmilesParserParams();
    ps.removeHs = false;

    std::unique_ptr<RDKit::RWMol> mol{RDKit::SmilesToMol(
        "[H]C([H])([H])C([H])([H])C([H])([H])C([H])([H])[H]", ps)};

    // Remove 2 Hs on the starting CH3-. and all Hs on the other CH3-
    std::vector<unsigned> atoms_ids{0, 2, 10};

    removeHs(*mol, atoms_ids);

    BOOST_CHECK_EQUAL(RDKit::MolToSmiles(*mol), "[H]CC([H])([H])C([H])([H])C");

    for (auto atom : mol->atoms()) {
        BOOST_CHECK_EQUAL(atom->getIsotope(), 0);
    }
}

[[nodiscard]] static std::unique_ptr<RDKit::RWMol> get_test_mol()
{
    std::unique_ptr<RDKit::RWMol> mol{RDKit::SmilesToMol("CCCCCCCCCCCCCCC")};
    for (auto& atom : mol->atoms()) {
        atom->setProp("orig_idx", atom->getIdx());
    }

    for (auto& bond : mol->bonds()) {
        bond->setProp("orig_idx", bond->getIdx());
    }

    return mol;
}

namespace bdata = boost::unit_test::data;

BOOST_TEST_DONT_PRINT_LOG_VALUE(std::vector<unsigned int>)
BOOST_TEST_DONT_PRINT_LOG_VALUE(Format)
BOOST_TEST_DONT_PRINT_LOG_VALUE(std::optional<int>)

BOOST_DATA_TEST_CASE(test_extract_atoms,
                     bdata::make(std::vector<std::vector<unsigned int>>{
                         {0, 2, 4, 6, 8, 10, 12},
                         {0, 0, 2, 2, 4, 4, 6, 6, 8, 8, 10, 10, 12, 12},
                         {0, 2, 4, 6, 8, 10, 12, 100, 200, 300},
                     }),
                     selected_atoms)
{
    auto mol = get_test_mol();

    std::vector<unsigned int> expected_atoms{0, 2, 4, 6, 8, 10, 12};
    auto extracted_mol = ExtractMolFragment(*mol, selected_atoms);
    BOOST_TEST(extracted_mol->getNumAtoms() == expected_atoms.size());

    std::vector<unsigned int> extracted_atoms;
    for (auto& atom : extracted_mol->atoms()) {
        extracted_atoms.push_back(atom->template getProp<int>("orig_idx"));
    }

    BOOST_TEST(extracted_atoms == expected_atoms);
}

BOOST_AUTO_TEST_CASE(test_extract_bonds)
{
    auto mol = get_test_mol();

    for (auto& bond : mol->bonds()) {
        bond->setProp("test_prop", true);
    }

    for (auto& bond : mol->bonds()) {
        auto begin_idx = bond->getBeginAtomIdx();
        auto end_idx = bond->getEndAtomIdx();
        auto extracted_mol = ExtractMolFragment(*mol, {begin_idx, end_idx});

        BOOST_TEST(extracted_mol->getNumBonds() == 1);
        BOOST_TEST(extracted_mol->getBondWithIdx(0)->getProp<bool>(
                       "test_prop") == true);

        BOOST_TEST(extracted_mol->getNumAtoms() == 2);
        BOOST_TEST(extracted_mol->getAtomWithIdx(0)->getProp<int>("orig_idx") ==
                   begin_idx);
        BOOST_TEST(extracted_mol->getAtomWithIdx(1)->getProp<int>("orig_idx") ==
                   end_idx);
    }
}

BOOST_AUTO_TEST_CASE(test_extract_bonds_with_stereo)
{
    // This test extracts atoms 4-7, which become atoms 0-3 in the fragment. It
    // then checks that bond 1-2 (fka 5-6) refers to the correctly renumbered
    // stereo atoms 0, 3, not the original 4, 7.
    std::unique_ptr<RDKit::RWMol> mol{RDKit::SmilesToMol("CCCCC/C=C/C")};
    //                                                    01234 5 6 7
    auto extracted_mol = ExtractMolFragment(*mol, {4, 5, 6, 7});
    auto bond = extracted_mol->getBondBetweenAtoms(1, 2);
    auto stereo_atoms = bond->getStereoAtoms();
    std::vector<unsigned int> expected_stereo_atoms{0, 3};
    BOOST_TEST(stereo_atoms == expected_stereo_atoms, per_element());
}

struct selected_components {
    std::vector<bool> selected_atoms;
    std::vector<bool> selected_bonds;
};

[[nodiscard]] static selected_components
get_selected_components(::RDKit::RWMol& mol,
                        const std::vector<unsigned int>& atom_ids)
{
    const auto num_atoms = mol.getNumAtoms();
    std::vector<bool> selected_atoms(num_atoms);
    for (auto& atom_idx : atom_ids) {
        if (atom_idx < num_atoms) {
            selected_atoms[atom_idx] = true;
        }
    }

    std::vector<bool> selected_bonds(mol.getNumBonds());
    for (auto& bond : mol.bonds()) {
        if (selected_atoms[bond->getBeginAtomIdx()] &&
            selected_atoms[bond->getEndAtomIdx()]) {
            selected_bonds[bond->getIdx()] = true;
        }
    }

    return {std::move(selected_atoms), std::move(selected_bonds)};
}

BOOST_DATA_TEST_CASE(test_extract_substance_groups,
                     (bdata::make(std::vector<std::vector<unsigned int>>{
                          {0, 1, 2, 3, 4, 5},
                          {0, 2, 4, 6, 8, 10, 12},
                          {0, 0, 2, 2, 4, 4, 6, 6, 8, 8, 10, 10, 12, 12},
                          {0, 2, 4, 6, 8, 10, 12, 100, 200, 300},
                      }) *
                      (bdata::make(std::vector<std::vector<unsigned int>>{
                           {},
                           {0, 1, 2, 3, 4},
                           {9, 10, 11},
                       }) *
                       bdata::make(std::vector<std::vector<unsigned int>>{
                           {},
                           {0, 1, 2},
                           {3, 4, 5},
                       }))) *
                         bdata::make(std::vector<std::vector<unsigned int>>{
                             {},
                             {3, 4},
                             {5, 6},
                         }),
                     selected_atoms_vec, sgroup_atoms, sgroup_bonds,
                     sgroup_patoms)
{
    auto mol = get_test_mol();

    ::RDKit::SubstanceGroup sgroup{mol.get(), "COP"};
    sgroup.setAtoms(sgroup_atoms);
    sgroup.setBonds(sgroup_bonds);
    sgroup.setParentAtoms(sgroup_patoms);
    ::RDKit::addSubstanceGroup(*mol, std::move(sgroup));

    auto has_selected_components = [&](auto& components, auto& ref_bitset) {
        return components.empty() ||
               std::all_of(
                   components.begin(), components.end(), [&](auto& idx) {
                       return idx < ref_bitset.size() && ref_bitset[idx];
                   });
    };

    auto extracted_mol = ExtractMolFragment(*mol, selected_atoms_vec);

    auto [selected_atoms, selected_bonds] =
        get_selected_components(*mol, selected_atoms_vec);
    // sgroup should only be copied if all components are selected
    auto flag = ::RDKit::getSubstanceGroups(*extracted_mol).size() == 1;
    BOOST_TEST(flag ==
               (has_selected_components(sgroup_atoms, selected_atoms) &&
                has_selected_components(sgroup_patoms, selected_atoms) &&
                has_selected_components(sgroup_bonds, selected_bonds)));

    // now make sure we copied the correct components
    if (flag) {
        auto& extracted_sgroup = ::RDKit::getSubstanceGroups(*extracted_mol)[0];
        for (auto& idx : extracted_sgroup.getAtoms()) {
            auto atom = extracted_mol->getAtomWithIdx(idx);
            BOOST_TEST(
                selected_atoms[atom->template getProp<int>("orig_idx")] ==
                true);
        }

        for (auto& idx : extracted_sgroup.getParentAtoms()) {
            auto atom = extracted_mol->getAtomWithIdx(idx);
            BOOST_TEST(
                selected_atoms[atom->template getProp<int>("orig_idx")] ==
                true);
        }

        for (auto& idx : extracted_sgroup.getBonds()) {
            auto bond = extracted_mol->getBondWithIdx(idx);
            BOOST_TEST(
                selected_bonds[bond->template getProp<int>("orig_idx")] ==
                true);
        }
    }
}

BOOST_DATA_TEST_CASE(test_extract_stereo_groups,
                     bdata::make(std::vector<std::vector<unsigned int>>{
                         {0, 1, 2, 3, 4, 5},
                         {0, 2, 4, 6, 8, 10, 12},
                         {0, 0, 2, 2, 4, 4, 6, 6, 8, 8, 10, 10, 12, 12},
                         {0, 2, 4, 6, 8, 10, 12, 100, 200, 300},
                     }) * (bdata::make(std::vector<std::vector<unsigned int>>{
                               {},
                               {0, 1, 2, 3, 4},
                               {9, 10, 11},
                           }) *
                           bdata::make(std::vector<std::vector<unsigned int>>{
                               {},
                               {0, 1, 2},
                               {3, 4, 5},
                           })),
                     selected_atoms_vec, stereo_group_atoms, stereo_group_bonds)
{
    auto mol = get_test_mol();

    std::vector<::RDKit::Atom*> sg_atoms;
    for (auto& idx : stereo_group_atoms) {
        sg_atoms.push_back(mol->getAtomWithIdx(idx));
    }
    std::vector<::RDKit::Bond*> sg_bonds;
    for (auto& idx : stereo_group_bonds) {
        sg_bonds.push_back(mol->getBondWithIdx(idx));
    }

    ::RDKit::StereoGroup stereo_group{::RDKit::StereoGroupType::STEREO_ABSOLUTE,
                                      std::move(sg_atoms), std::move(sg_bonds)};
    mol->setStereoGroups({std::move(stereo_group)});

    auto has_selected_components = [&](auto& components, auto& ref_bitset) {
        return components.empty() ||
               std::all_of(
                   components.begin(), components.end(), [&](auto& idx) {
                       return idx < ref_bitset.size() && ref_bitset[idx];
                   });
    };

    auto extracted_mol = ExtractMolFragment(*mol, selected_atoms_vec);

    auto [selected_atoms, selected_bonds] =
        get_selected_components(*mol, selected_atoms_vec);

    // stereo group should only be copied if all components are selected
    auto flag = extracted_mol->getStereoGroups().size() == 1;
    BOOST_TEST(flag ==
               (has_selected_components(stereo_group_atoms, selected_atoms) &&
                has_selected_components(stereo_group_bonds, selected_bonds)));

    // now make sure we copied the correct components
    if (flag) {
        auto& extracted_stereo_group = extracted_mol->getStereoGroups()[0];
        for (auto& atom : extracted_stereo_group.getAtoms()) {
            BOOST_TEST(
                selected_atoms[atom->template getProp<int>("orig_idx")] ==
                true);
        }

        for (auto& bond : extracted_stereo_group.getBonds()) {
            BOOST_TEST(
                selected_bonds[bond->template getProp<int>("orig_idx")] ==
                true);
        }
    }
}

BOOST_AUTO_TEST_CASE(TestCombineMonomericMolsUnsupportedInputs)
{
    using namespace schrodinger::rdkit_extensions;

    // atomistic mol is not supported
    {
        auto mol1 = RDKit::v2::SmilesParse::MolFromSmiles("CC");
        auto mol2 = RDKit::v2::SmilesParse::MolFromSmiles("CC");
        BOOST_CHECK_THROW(CombineMonomericMols(*mol1, *mol2),
                          std::invalid_argument);
    }
    // polymer group is not supported
    {
        auto mol1 = helm::helm_to_rdkit(
            R"(PEPTIDE1{A}|PEPTIDE2{D}$$G3(PEPTIDE1,PEPTIDE2)$$V2.0)");
        auto mol2 = helm::helm_to_rdkit(R"(PEPTIDE1{A}|PEPTIDE2{D}$$$$V2.0)");
        BOOST_CHECK_THROW(CombineMonomericMols(*mol1, *mol2),
                          std::invalid_argument);
    }
    // extended annotation is not supported
    {
        auto mol1 = helm::helm_to_rdkit(R"(PEPTIDE1{A}|PEPTIDE2{D}$$$$V2.0)");
        auto mol2 = helm::helm_to_rdkit(
            R"(PEPTIDE1{A}|PEPTIDE2{D}$$${"hello":"value"}$V2.0)");
        BOOST_CHECK_THROW(CombineMonomericMols(*mol1, *mol2),
                          std::invalid_argument);
    }
}

BOOST_DATA_TEST_CASE(
    TestCombineMonomericMols,
    bdata::make(std::vector<CombineMonomericMolsTestData>{
        // different polymer ids
        {"CHEM1{A}$$$$V2.0", "CHEM2{B}$$$$V2.0", "CHEM1{A}|CHEM2{B}$$$$V2.0"},
        {"CHEM2{A}$$$$V2.0", "CHEM1{B}$$$$V2.0", "CHEM2{A}|CHEM1{B}$$$$V2.0"},
        // conflicting polymer ids
        {"CHEM1{A}$$$$V2.0", "CHEM1{B}$$$$V2.0", "CHEM1{A}|CHEM2{B}$$$$V2.0"},
        {"CHEM2{A}$$$$V2.0", "CHEM2{B}$$$$V2.0", "CHEM2{A}|CHEM3{B}$$$$V2.0"},
        // different polymers
        {"PEPTIDE1{A}$$$$V2.0", "CHEM1{B}$$$$V2.0",
         "PEPTIDE1{A}|CHEM1{B}$$$$V2.0"},
        {"PEPTIDE1{A}|CHEM1{A}$$$$V2.0", "CHEM1{B}$$$$V2.0",
         "PEPTIDE1{A}|CHEM1{A}|CHEM2{B}$$$$V2.0"},
        // monomer repetitions
        {"PEPTIDE1{A'4'}$$$$V2.0", "PEPTIDE2{B'7'}$$$$V2.0",
         "PEPTIDE1{A'4'}|PEPTIDE2{B'7'}$$$$V2.0"},
        // polymer annotations
        {R"(PEPTIDE1{A}"Hello"$$$$V2.0)", R"(PEPTIDE2{B}"Hi"$$$$V2.0)",
         R"(PEPTIDE1{A}"Hello"|PEPTIDE2{B}"Hi"$$$$V2.0)"},
    }),
    test_data)
{
    using namespace schrodinger::rdkit_extensions;

    auto mol1 = helm::helm_to_rdkit(test_data.mol1);
    auto mol2 = helm::helm_to_rdkit(test_data.mol2);
    auto combined = CombineMonomericMols(*mol1, *mol2);
    BOOST_TEST(helm::rdkit_to_helm(*combined) == test_data.expected);
}

// clang-format off
BOOST_DATA_TEST_CASE(TestCombineMols,
                     bdata::make(std::vector<CombineMonomericMolsTestData>{
 {"PEPTIDE1{A}$$$$V2.0",            "PEPTIDE1{C}$$$$V2.0",         "PEPTIDE1{A}|PEPTIDE2{C}$$$$V2.0"},
 {"PEPTIDE1{A}$$$$V2.0",            "PEPTIDE2{C}$$$$V2.0",         "PEPTIDE1{A}|PEPTIDE2{C}$$$$V2.0"},
                         // clang-format on
                     }),
                     test_data)
{
    using namespace schrodinger::rdkit_extensions;

    auto mol1 = helm::helm_to_rdkit(test_data.mol1);
    auto mol2 = helm::helm_to_rdkit(test_data.mol2);
    // monomeristic + monomeristic
    {
        auto combined = CombineMols(*mol1, *mol2);
        BOOST_TEST(helm::rdkit_to_helm(*combined) == test_data.expected);
    }

    // monomeristic + atomistic
    {
        auto atomistic2 = toAtomistic(*mol2);
        auto combined = CombineMols(*mol1, *atomistic2);
        BOOST_TEST(helm::rdkit_to_helm(*combined) == test_data.expected);
    }

    // atomistic + monomeristic
    {
        auto atomistic1 = toAtomistic(*mol1);
        auto combined = CombineMols(*atomistic1, *mol2);
        BOOST_TEST(helm::rdkit_to_helm(*combined) == test_data.expected);
    }
}

BOOST_AUTO_TEST_CASE(TestCombineMolsWithUnknownMonomer)
{
    using namespace schrodinger::rdkit_extensions;

    auto mol1 = helm::helm_to_rdkit("PEPTIDE1{A}$$$$V2.0");
    auto mol2 = RDKit::v2::SmilesParse::MolFromSmiles("CC");
    // monomeristic + atomistic
    {
        auto combined = CombineMols(*mol1, *mol2);
        BOOST_TEST(helm::rdkit_to_helm(*combined) ==
                   "PEPTIDE1{A}|CHEM1{[CC]}$$$$V2.0");
    }

    // atomistic + monomeristic
    {
        auto combined = CombineMols(*mol2, *mol1);
        BOOST_TEST("CHEM1{[CC]}|PEPTIDE1{A}$$$$V2.0" ==
                   helm::rdkit_to_helm(*combined));
    }
}

BOOST_DATA_TEST_CASE(TestRemoveHsPreservesHydrides,
                     bdata::make(std::vector<std::string>{
                         "[H-]->[Li+]",
                         "[H-]->[Fe+2]",
                     }),
                     test_smiles)
{
    using namespace RDKit::v2::SmilesParse;

    auto mol = MolFromSmiles(
        test_smiles, SmilesParserParams{.removeHs = false, .replacements = {}});

    // should preserve the hydrides
    removeHs(*mol);

    BOOST_TEST(RDKit::MolToSmiles(*mol) == test_smiles);
}

/**
 * @return the given text parsed with to_rdkit, with an up-to-date property
 * cache
 */
static boost::shared_ptr<RDKit::RWMol>
get_mol(const std::string& text, const Format format = Format::SMILES)
{
    auto mol = to_rdkit(text, format);
    mol->updatePropertyCache(/* strict = */ false);
    return mol;
}

BOOST_DATA_TEST_CASE(
    test_make_redundant_h_counts_implicit,
    bdata::make(
        std::vector<std::tuple<std::string, unsigned int, unsigned int>>{
            {"[C@@H](F)(Cl)Br", 0, 1},
            {"C[CH2]C", 1, 2},
            {"C[NH3+]", 1, 3},
        }),
    smiles, atom_idx, expected_hs)
{
    auto mol = get_mol(smiles);
    const auto* atom = mol->getAtomWithIdx(atom_idx);
    BOOST_REQUIRE_EQUAL(atom->getNumExplicitHs(), expected_hs);
    const auto chiral_tag = atom->getChiralTag();

    make_redundant_h_counts_implicit(*mol);
    BOOST_TEST(atom->getNumExplicitHs() == 0);
    BOOST_TEST(!atom->getNoImplicit());
    BOOST_TEST(atom->getTotalNumHs() == expected_hs);
    BOOST_CHECK(atom->getChiralTag() == chiral_tag);
    BOOST_TEST(RDKit::MolToSmiles(*mol) ==
               RDKit::MolToSmiles(*get_mol(smiles)));
}

BOOST_DATA_TEST_CASE(test_make_redundant_h_counts_implicit_preserves_counts,
                     bdata::make(std::vector<std::tuple<std::string, Format>>{
                         // aromatic heteroatoms
                         {"[nH]1cccc1", Format::SMILES},
                         {"[nH+]1ccccc1", Format::SMILES},
                         // radical
                         {"[CH3]", Format::SMILES},
                         // counts that RDKit wouldn't infer
                         {"[PH4]C", Format::SMILES},
                         {"[CH4]C", Format::SMILES},
                         // query atom
                         {"[CH3]C", Format::SMARTS},
                     }),
                     text, format)
{
    auto mol = get_mol(text, format);
    const auto* atom = mol->getAtomWithIdx(0);
    const auto explicit_hs = atom->getNumExplicitHs();
    BOOST_REQUIRE(explicit_hs > 0);
    const auto no_implicit = atom->getNoImplicit();

    make_redundant_h_counts_implicit(*mol);
    BOOST_TEST(atom->getNumExplicitHs() == explicit_hs);
    BOOST_TEST(atom->getNoImplicit() == no_implicit);
}

BOOST_AUTO_TEST_CASE(test_make_redundant_h_counts_implicit_skips_query_bonds)
{
    auto mol = get_mol("C[CH2]C");
    RDKit::QueryBond query_bond(RDKit::Bond::SINGLE);
    query_bond.setQuery(RDKit::makeSingleOrAromaticBondQuery());
    mol->replaceBond(0, &query_bond);
    const auto* atom = mol->getAtomWithIdx(1);
    BOOST_REQUIRE(!atom->hasQuery());
    BOOST_REQUIRE_EQUAL(atom->getNumExplicitHs(), 2);

    make_redundant_h_counts_implicit(*mol);
    BOOST_TEST(atom->getNumExplicitHs() == 2);
    BOOST_TEST(atom->getNoImplicit());
}

/**
 * RDKit's removeHs leaves a fixed H count on a stereocenter whose H atom is
 * removed. Make sure that both removeHs overloads hand that count back to
 * RDKit, without disturbing the stereochemistry or any protected H atoms.
 */
BOOST_DATA_TEST_CASE(test_removeHs_leaves_no_fixed_h_count_on_stereocenter,
                     bdata::make({false, true}), remove_selected_hs)
{
    const std::string smiles = "FC[C@H](Cl)Br";
    const unsigned int stereocenter_idx = 2;
    auto mol = get_mol(smiles);
    make_redundant_h_counts_implicit(*mol);
    const auto* stereocenter = mol->getAtomWithIdx(stereocenter_idx);
    BOOST_REQUIRE_EQUAL(stereocenter->getNumExplicitHs(), 0);
    const auto chiral_tag = stereocenter->getChiralTag();
    BOOST_REQUIRE(chiral_tag != RDKit::Atom::CHI_UNSPECIFIED);
    const auto expected_smiles = RDKit::MolToSmiles(*mol);

    schrodinger::rdkit_extensions::compute2DCoords(*mol);
    schrodinger::rdkit_extensions::addHs(*mol);
    BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), 8);
    if (remove_selected_hs) {
        // Only remove the stereocenter's H, so the CH2 Hs are protected
        removeHs(*mol, {stereocenter_idx});
        BOOST_TEST(mol->getNumAtoms() == 7);
        for (auto* atom : mol->atoms()) {
            BOOST_TEST(atom->getIsotope() == 0);
        }
        BOOST_TEST(mol->getAtomWithIdx(1)->getDegree() == 4);
    } else {
        removeHs(*mol);
        BOOST_TEST(mol->getNumAtoms() == 5);
        BOOST_TEST(RDKit::MolToSmiles(*mol) == expected_smiles);
    }
    BOOST_TEST(stereocenter->getNumExplicitHs() == 0);
    BOOST_TEST(!stereocenter->getNoImplicit());
    BOOST_TEST(stereocenter->getTotalNumHs() == 1);
    BOOST_CHECK(stereocenter->getChiralTag() == chiral_tag);
}

/**
 * removeHs only changes the H counts that the removal itself added, so
 * deliberately fixed counts elsewhere in the molecule are kept
 */
BOOST_AUTO_TEST_CASE(test_removeHs_keeps_other_fixed_h_counts)
{
    auto mol = get_mol("[CH4]C[nH]1cccc1");
    const auto* methane_carbon = mol->getAtomWithIdx(0);
    const auto* nitrogen = mol->getAtomWithIdx(2);
    BOOST_REQUIRE_EQUAL(methane_carbon->getNumExplicitHs(), 4);
    BOOST_REQUIRE_EQUAL(nitrogen->getNumExplicitHs(), 1);
    removeHs(*mol);
    BOOST_TEST(methane_carbon->getNumExplicitHs() == 4);
    BOOST_TEST(methane_carbon->getNoImplicit());
    BOOST_TEST(nitrogen->getNumExplicitHs() == 1);
    BOOST_TEST(nitrogen->getNoImplicit());
}

/**
 * If an atom has both a fixed H count and an H atom, removeHs only lets RDKit
 * infer the H that it removed, so the fixed count is kept
 */
BOOST_AUTO_TEST_CASE(test_removeHs_keeps_fixed_h_count_on_atom_with_h_atom)
{
    RDKit::SmilesParserParams params;
    params.removeHs = false;
    std::unique_ptr<RDKit::RWMol> mol(RDKit::SmilesToMol("[H][CH2]C", params));
    BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), 3);
    BOOST_REQUIRE_EQUAL(mol->getAtomWithIdx(1)->getNumExplicitHs(), 2);

    removeHs(*mol);
    BOOST_REQUIRE_EQUAL(mol->getNumAtoms(), 2);
    const auto* carbon = mol->getAtomWithIdx(0);
    BOOST_TEST(carbon->getNumExplicitHs() == 2);
    BOOST_TEST(carbon->getNumImplicitHs() == 1);
    BOOST_TEST(!carbon->getNoImplicit());
}

/**
 * Parse the text, then bond a new carbon to the specified atom
 * @return the parsed molecule
 */
static boost::shared_ptr<RDKit::RWMol>
get_mol_with_new_bond(const std::string& text, const unsigned int atom_idx,
                      const Format format = Format::SMILES)
{
    auto mol = get_mol(text, format);
    const auto new_atom_idx = mol->addAtom(new RDKit::Atom(6), false, true);
    mol->addBond(atom_idx, new_atom_idx, RDKit::Bond::SINGLE);
    mol->updatePropertyCache(/* strict = */ false);
    return mol;
}

BOOST_AUTO_TEST_CASE(test_release_h_count_aromatic_nh)
{
    auto mol = get_mol_with_new_bond("[nH]1cccc1", 0);
    auto* atom = mol->getAtomWithIdx(0);
    BOOST_REQUIRE(atom->hasValenceViolation());
    release_h_count_causing_valence_violation(*atom);
    BOOST_TEST(atom->getTotalNumHs() == 0);
    BOOST_TEST(atom->getIsAromatic());
    BOOST_TEST(atom->getNoImplicit());
    BOOST_TEST(!atom->hasValenceViolation());
}

BOOST_AUTO_TEST_CASE(test_release_h_count_hypervalent)
{
    auto mol = get_mol_with_new_bond("C[PH4]", 1);
    auto* atom = mol->getAtomWithIdx(1);
    BOOST_REQUIRE(atom->hasValenceViolation());
    release_h_count_causing_valence_violation(*atom);
    BOOST_TEST(atom->getNumExplicitHs() == 3);
    BOOST_TEST(atom->getNoImplicit());
    BOOST_TEST(!atom->hasValenceViolation());
}

BOOST_AUTO_TEST_CASE(test_release_h_count_makes_remaining_count_implicit)
{
    auto mol = get_mol_with_new_bond("C[NH]C", 1);
    auto* atom = mol->getAtomWithIdx(1);
    BOOST_REQUIRE_EQUAL(atom->getNumExplicitHs(), 1);
    BOOST_REQUIRE(atom->hasValenceViolation());
    release_h_count_causing_valence_violation(*atom);
    BOOST_TEST(atom->getTotalNumHs() == 0);
    BOOST_TEST(!atom->getNoImplicit());
    BOOST_TEST(!atom->hasValenceViolation());

    // Since RDKit now infers the H count, removing the new bond restores the H
    mol->removeBond(1, 3);
    mol->updatePropertyCache(/* strict = */ false);
    BOOST_TEST(atom->getTotalNumHs() == 1);
}

BOOST_AUTO_TEST_CASE(test_release_h_count_restores_hs_that_are_not_the_cause)
{
    auto mol = get_mol_with_new_bond("C[CH](C)(C)C", 1);
    auto* atom = mol->getAtomWithIdx(1);
    BOOST_REQUIRE_EQUAL(atom->getDegree(), 5);
    BOOST_REQUIRE(atom->hasValenceViolation());
    release_h_count_causing_valence_violation(*atom);
    BOOST_TEST(atom->getNumExplicitHs() == 1);
    BOOST_TEST(atom->getNoImplicit());
    BOOST_TEST(atom->hasValenceViolation());
}

BOOST_DATA_TEST_CASE(
    test_get_aromatic_heteroatom_h_balance,
    bdata::make(std::vector<std::tuple<std::string, std::optional<int>>>{
        {"[nH]1cccc1", 1},
        {"Cn1cccc1", 1},
        {"[n-]1cccc1", 1},
        {"n1ccccc1", 0},
        {"[nH+]1ccccc1", 0},
        {"C[n+]1ccccc1", 0},
        {"o1cccc1", 0},
        {"c1ccccc1", std::nullopt},
        {"CN", std::nullopt},
    }),
    smiles, expected_balance)
{
    auto mol = get_mol(smiles);
    const auto* atom = mol->getAtomWithIdx(smiles.starts_with("C") ? 1 : 0);
    BOOST_TEST(get_aromatic_heteroatom_h_balance(*atom) == expected_balance);
}

BOOST_AUTO_TEST_CASE(test_get_aromatic_heteroatom_h_balance_ignores_queries)
{
    BOOST_TEST(!get_aromatic_heteroatom_h_balance(
                    *get_mol("[nH]1cccc1", Format::SMARTS)->getAtomWithIdx(0))
                    .has_value());
}

BOOST_AUTO_TEST_CASE(test_restore_aromatic_heteroatom_h_count)
{
    auto mol = get_mol("Cn1cccc1");
    auto* nitrogen = mol->getAtomWithIdx(1);
    const auto h_balance = get_aromatic_heteroatom_h_balance(*nitrogen);
    BOOST_REQUIRE(h_balance.has_value());
    mol->removeAtom(0u);
    mol->updatePropertyCache(/* strict = */ false);
    BOOST_REQUIRE_EQUAL(nitrogen->getTotalNumHs(), 0);

    restore_aromatic_heteroatom_h_count(*nitrogen, *h_balance);
    BOOST_TEST(nitrogen->getTotalNumHs() == 1);
    BOOST_TEST(!nitrogen->hasValenceViolation());
    BOOST_TEST(RDKit::MolToSmiles(*mol) == "c1cc[nH]c1");

    // The balance is now restored, so a second call does nothing
    restore_aromatic_heteroatom_h_count(*nitrogen, *h_balance);
    BOOST_TEST(nitrogen->getTotalNumHs() == 1);
}

BOOST_AUTO_TEST_CASE(test_restore_aromatic_heteroatom_h_count_never_removes_hs)
{
    auto mol = get_mol("[nH]1cccc1");
    auto* nitrogen = mol->getAtomWithIdx(0);
    restore_aromatic_heteroatom_h_count(*nitrogen, 0);
    BOOST_TEST(nitrogen->getTotalNumHs() == 1);
}

BOOST_AUTO_TEST_CASE(test_restore_aromatic_heteroatom_h_count_avoids_violation)
{
    auto mol = get_mol("[nH]1cccc1");
    auto* nitrogen = mol->getAtomWithIdx(0);
    // Asking for a second H would give the N a valence violation
    restore_aromatic_heteroatom_h_count(*nitrogen, 2);
    BOOST_TEST(nitrogen->getTotalNumHs() == 1);
    BOOST_TEST(!nitrogen->hasValenceViolation());
}

BOOST_AUTO_TEST_CASE(test_release_h_count_ignores_queries)
{
    auto mol = get_mol_with_new_bond("[CH3]C", 0, Format::SMARTS);
    auto* atom = mol->getAtomWithIdx(0);
    BOOST_REQUIRE(atom->hasQuery());
    release_h_count_causing_valence_violation(*atom);
    BOOST_TEST(atom->getNumExplicitHs() == 3);
    BOOST_TEST(atom->getNoImplicit());
}

BOOST_DATA_TEST_CASE(TestExtractMolFragmentWithPolymerGroups,
                     bdata::make(std::vector<std::string>{
                         "G1(CHEM1,CHEM2)",              // exclusive list
                         "G1(CHEM1+CHEM2)",              // union
                         "G1(CHEM1+CHEM2)|G2(G1,CHEM2)", // nested
                         "G1(CHEM1:0.5,CHEM2:0.1-1.3)",  // ratios
                     }),
                     polymer_groups)
{
    using namespace schrodinger::rdkit_extensions;

    const auto mol = helm::helm_to_rdkit("CHEM1{*}|CHEM2{*}|CHEM3{*}$$" +
                                         polymer_groups + "$$V2.0");

    // only extract CHEM1
    {
        auto extracted_mol = ExtractMolFragment(*mol, {0});
        BOOST_TEST(helm::rdkit_to_helm(*extracted_mol) == "CHEM1{*}$$$$V2.0");
    }

    // only extract CHEM2
    {
        auto extracted_mol = ExtractMolFragment(*mol, {1});
        BOOST_TEST(helm::rdkit_to_helm(*extracted_mol) == "CHEM2{*}$$$$V2.0");
    }

    // only extract CHEM3
    {
        auto extracted_mol = ExtractMolFragment(*mol, {2});
        BOOST_TEST(helm::rdkit_to_helm(*extracted_mol) == "CHEM3{*}$$$$V2.0");
    }

    // only extract CHEM1 + CHEM3
    {
        auto extracted_mol = ExtractMolFragment(*mol, {0, 2});
        BOOST_TEST(helm::rdkit_to_helm(*extracted_mol) ==
                   "CHEM1{*}|CHEM3{*}$$$$V2.0");
    }

    // only extract CHEM2 + CHEM3
    {
        auto extracted_mol = ExtractMolFragment(*mol, {1, 2});
        BOOST_TEST(helm::rdkit_to_helm(*extracted_mol) ==
                   "CHEM2{*}|CHEM3{*}$$$$V2.0");
    }

    // only extract CHEM1 + CHEM2
    auto extracted_mol = ExtractMolFragment(*mol, {0, 1});
    BOOST_TEST(helm::rdkit_to_helm(*extracted_mol) ==
               "CHEM1{*}|CHEM2{*}$$" + polymer_groups + "$$V2.0");
};

BOOST_AUTO_TEST_CASE(TestCopyMolProperties_CopiesUserProperties)
{
    using namespace schrodinger::rdkit_extensions;

    auto source = RDKit::v2::SmilesParse::MolFromSmiles("CC");
    auto dest = RDKit::v2::SmilesParse::MolFromSmiles("CCC");

    source->setProp("user_string", std::string("test"));
    source->setProp("user_int", 42);
    source->setProp("user_double", 3.14);

    CopyMolProperties(*source, *dest);

    BOOST_TEST(dest->getProp<std::string>("user_string") == "test");
    BOOST_TEST(dest->getProp<int>("user_int") == 42);
    BOOST_TEST(dest->getProp<double>("user_double") == 3.14);
}

BOOST_AUTO_TEST_CASE(TestCopyMolProperties_ExcludesInternalProperties)
{
    using namespace schrodinger::rdkit_extensions;

    auto source = RDKit::v2::SmilesParse::MolFromSmiles("C1CCCCC1");
    auto dest = RDKit::v2::SmilesParse::MolFromSmiles("C");

    source->getRingInfo(); // Creates computed properties
    source->setProp("_CoarseGrain", std::string("internal"));
    source->setProp("HELM_MODEL", std::string("helm"));
    source->setProp("user_prop", std::string("should_copy"));

    CopyMolProperties(*source, *dest);

    BOOST_TEST(dest->getProp<std::string>("user_prop") == "should_copy");
    BOOST_TEST(!dest->hasProp("_CoarseGrain"));
    BOOST_TEST(!dest->hasProp("HELM_MODEL"));
    BOOST_TEST(dest->getRingInfo()->numRings() == 0); // Computed fresh
}

BOOST_AUTO_TEST_CASE(TestCopyMolProperties_InConversions)
{
    using namespace schrodinger::rdkit_extensions;

    auto monomer_mol = helm::helm_to_rdkit("PEPTIDE1{A.C}$$$$V2.0");
    monomer_mol->setProp("experiment_id", std::string("EXP-001"));
    monomer_mol->setProp("temperature", 298.15);

    auto atomistic_mol = toAtomistic(*monomer_mol);

    BOOST_TEST(atomistic_mol->getProp<std::string>("experiment_id") ==
               "EXP-001");
    BOOST_TEST(atomistic_mol->getProp<double>("temperature") == 298.15);
    BOOST_TEST(!atomistic_mol->hasProp("HELM_MODEL"));
}
