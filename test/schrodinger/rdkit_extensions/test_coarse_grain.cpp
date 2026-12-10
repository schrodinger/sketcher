/* -------------------------------------------------------------------------
 * Tests class schrodinger::rdkit_extensions:: coarse_grain
 *
 * Copyright Schrodinger LLC, All Rights Reserved.
 --------------------------------------------------------------------------- */

#define BOOST_TEST_MODULE rdkit_extensions_coarse_grain

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

#include <string>
#include <vector>

#include <rdkit/GraphMol/FileParsers/FileParsers.h>
#include <rdkit/GraphMol/GraphMol.h>
#include <rdkit/GraphMol/MonomerInfo.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/SmilesParse/SmilesWrite.h>
#include <rdkit/GraphMol/Substruct/SubstructMatch.h>
#include <rdkit/RDGeneral/RDLog.h>

#include "schrodinger/rdkit_extensions/capture_rdkit_log.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/rdkit_extensions/atomistic_conversions.h"
#include "schrodinger/rdkit_extensions/convert.h"
#include "schrodinger/rdkit_extensions/helm.h"
#include "test_common.h"

using namespace schrodinger::rdkit_extensions;
namespace bdata = boost::unit_test::data;

BOOST_AUTO_TEST_CASE(TestBasicCoarseGrainMol)
{
    ::RDKit::RWMol monomer_mol;
    auto monomer_idx1 = addMonomer(monomer_mol, "A", 1, "PEPTIDE1");
    auto monomer_idx2 = addMonomer(monomer_mol, "G");
    auto monomer_idx3 = addMonomer(monomer_mol, "C");
    addConnection(monomer_mol, monomer_idx1, monomer_idx2);
    addConnection(monomer_mol, monomer_idx2, monomer_idx3);
    assignChains(monomer_mol);

    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::HELM),
                      "PEPTIDE1{A.G.C}$$$$V2.0");
    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::FASTA), ">\nAGC\n");

    // making it a cyclic peptide
    addConnection(monomer_mol, 2, 0);
    assignChains(monomer_mol);
    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::HELM),
                      "PEPTIDE1{A.G.C}$PEPTIDE1,PEPTIDE1,3:R2-1:R1$$$V2.0");
    // This is a cyclic peptide, should FASTA throw?
    // BOOST_CHECK_THROW(to_string(monomer_mol, Format::FASTA),
    // std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(TestBranchesCoarseGrain)
{
    ::RDKit::RWMol monomer_mol;
    auto monomer_idx1 = addMonomer(monomer_mol, "A", 1, "PEPTIDE1");
    auto monomer_idx2 = addMonomer(monomer_mol, "C");
    auto monomer_branch = addMonomer(monomer_mol, "A");
    auto monomer_idx3 = addMonomer(monomer_mol, "C");
    auto monomer_idx4 = addMonomer(monomer_mol, "T");

    addConnection(monomer_mol, monomer_idx1, monomer_idx2);
    addConnection(monomer_mol, monomer_idx2, monomer_idx3);
    addConnection(monomer_mol, monomer_idx3, monomer_idx4);
    addConnection(monomer_mol, monomer_idx2, monomer_branch,
                  ConnectionType::SIDECHAIN);
    assignChains(monomer_mol);
    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::HELM),
                      "PEPTIDE1{A.C(A)C.T}$$$$V2.0");

    auto monomer_branch2 = addMonomer(monomer_mol, "A");
    addConnection(monomer_mol, monomer_idx3, monomer_branch2,
                  ConnectionType::SIDECHAIN);
    assignChains(monomer_mol);
    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::HELM),
                      "PEPTIDE1{A.C(A)C(A)T}$$$$V2.0");
    // TODO (SHARED-10771): Fix HELM writer, there should be a `.` bewteen
    // consecutive branches
}

BOOST_AUTO_TEST_CASE(TestTwoChainsWithSameID)
{
    // Create two chains with the same ID to see if assignChains()
    // overrides them with unique chain IDs.
    ::RDKit::RWMol monomer_mol;
    auto peptide1_a = addMonomer(monomer_mol, "A", 1, "PEPTIDE1");
    auto peptide1_g = addMonomer(monomer_mol, "G");
    addConnection(monomer_mol, peptide1_a, peptide1_g);

    auto peptide2_c = addMonomer(monomer_mol, "C", 1, "PEPTIDE1");
    auto peptide2_t = addMonomer(monomer_mol, "T");
    addConnection(monomer_mol, peptide2_c, peptide2_t);

    assignChains(monomer_mol);

    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::HELM),
                      "PEPTIDE1{A.G}|PEPTIDE2{C.T}$$$$V2.0");
}

BOOST_AUTO_TEST_CASE(TestMultipleChainsCoarseGrainMol)
{
    ::RDKit::RWMol monomer_mol;
    auto monomer_idx1 = addMonomer(monomer_mol, "A", 1, "PEPTIDE1");
    auto monomer_idx2 = addMonomer(monomer_mol, "G");
    auto monomer_idx3 = addMonomer(monomer_mol, "C");
    addConnection(monomer_mol, monomer_idx1, monomer_idx2);
    addConnection(monomer_mol, monomer_idx2, monomer_idx3);

    auto monomer_idx4 = addMonomer(monomer_mol, "T", 1, "PEPTIDE2");
    auto monomer_idx5 = addMonomer(monomer_mol, "C");
    auto monomer_idx6 = addMonomer(monomer_mol, "A");
    addConnection(monomer_mol, monomer_idx4, monomer_idx5);
    addConnection(monomer_mol, monomer_idx5, monomer_idx6);

    addConnection(monomer_mol, monomer_idx3, monomer_idx4,
                  ConnectionType::SIDECHAIN);
    assignChains(monomer_mol);

    BOOST_CHECK(monomer_mol.getAtomWithIdx(monomer_idx4)
                    ->getProp<bool>(BRANCH_MONOMER));
    BOOST_CHECK(!monomer_mol.getAtomWithIdx(monomer_idx3)
                     ->getProp<bool>(BRANCH_MONOMER));
    BOOST_CHECK_EQUAL(
        to_string(monomer_mol, Format::HELM),
        "PEPTIDE1{A.G.C}|PEPTIDE2{T.C.A}$PEPTIDE1,PEPTIDE2,3:R3-1:R1$$$V2.0");
}

BOOST_AUTO_TEST_CASE(TestAssignChainsSplitsDisconnectedMonomers)
{
    const std::string helm_str = "PEPTIDE1{A}|PEPTIDE2{A}$$$$V2.0";
    auto monomer_mol = to_rdkit(helm_str, Format::HELM);

    // Simulate two disconnected monomers that were incorrectly assigned to
    // the same polymer before assignChains().
    auto* residue_info = static_cast<RDKit::AtomPDBResidueInfo*>(
        monomer_mol->getAtomWithIdx(1)->getMonomerInfo());
    BOOST_REQUIRE(residue_info != nullptr);
    residue_info->setChainId("PEPTIDE1");

    assignChains(*monomer_mol);

    BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM), helm_str);
}

BOOST_AUTO_TEST_CASE(TestAssignChainsRenumbersSplitChains)
{
    const std::string helm_str =
        "PEPTIDE1{A}|PEPTIDE2{C.A.C}$PEPTIDE2,PEPTIDE2,1:R3-3:R3$$$V2.0";
    auto monomer_mol = to_rdkit(helm_str, Format::HELM);

    // Simulate a valid sub-chain split out of a larger stale parent chain.
    // The sequence order is already valid, so assignChains() must still
    // renumber residues to avoid out-of-range HELM connection references.
    for (auto atom_idx = 1u; atom_idx < monomer_mol->getNumAtoms();
         ++atom_idx) {
        auto* residue_info = static_cast<RDKit::AtomPDBResidueInfo*>(
            monomer_mol->getAtomWithIdx(atom_idx)->getMonomerInfo());
        BOOST_REQUIRE(residue_info != nullptr);
        residue_info->setChainId("PEPTIDE1");
        residue_info->setResidueNumber(67 + atom_idx);
    }

    assignChains(*monomer_mol);

    BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM), helm_str);
}

BOOST_AUTO_TEST_CASE(TestAtomisticSmilesToCGString)
{
    {
        std::unique_ptr<::RDKit::RWMol> mol(::RDKit::SmilesToMol(
            "CC[C@H](C)[C@H](NC(=O)[C@H](CC(C)C)NC(=O)[C@H](CCC(=O)O)NC(=O)[C@"
            "H](CCC(=O)O)NC(=O)[C@@H](NC(=O)[C@H](CC(C)C)NC(=O)[C@H](CO)NC(=O)["
            "C@@H](NC(=O)[C@@H](N)Cc1ccc(O)cc1)[C@@H](C)O)[C@@H](C)CC)C(=O)N[C@"
            "@H](CCCCN)C(=O)N[C@@H](CCCCN)C(=O)N[C@H](C(=O)N[C@@H](CCC(=O)O)C(="
            "O)N[C@@H](CCC(=O)O)C(=O)N[C@@H](CCC(N)=O)C(=O)N[C@@H](CCC(N)=O)C(="
            "O)N[C@@H](CCCCN)C(=O)N[C@@H](CCCCN)C(=O)N[C@@H](CC(N)=O)C(=O)N[C@@"
            "H](CCC(=O)O)C(=O)N[C@@H](CCC(=O)O)C(=O)N[C@@H](CCC(=O)O)C(=O)N[C@@"
            "H](CC(C)C)C(=O)N[C@@H](CCCCN)C(=O)N[C@@H](CCCCN)C(=O)N[C@@H](CC(C)"
            "C)C(=O)N[C@@H](CCC(=O)O)C(=O)N[C@@H](CCC(=O)O)C(=O)N[C@@H](Cc1c["
            "nH]c2ccccc12)C(=O)N[C@@H](C)C(=O)N[C@@H](CCCCN)C(=O)N[C@@H](CCCCN)"
            "C(=O)N[C@@H](Cc1c[nH]c2ccccc12)C(=O)N[C@@H](CC(N)=O)C(=O)N[C@@H]("
            "Cc1c[nH]c2ccccc12)C(=O)N[C@@H](Cc1ccccc1)C(=O)O)[C@@H](C)O"));
        bool use_residue_info = false;
        auto monomer_mol = toMonomeric(*mol, use_residue_info);
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{Y.T.S.L.I.E.E.L.I.K.K.T.E.E.Q.Q.K.K.N.E.E."
                          "E.L.K.K.L.E.E.W.A.K.K.W.N.W.F}$$$$V2.0");
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::FASTA),
                          ">\nYTSLIEELIKKTEEQQKKNEEELKKLEEWAKKWNWF\n");
    }

    {
        // cyclic peptide
        std::unique_ptr<::RDKit::RWMol> mol(::RDKit::SmilesToMol(
            "CCC(C)[C@@H]1NC(=O)C2CCCN2C(=O)[C@H](CCCCN)NC(=O)[C@H](CC(N)=O)NC("
            "=O)[C@H](CC(C)C)NC(=O)[C@H](Cc2c[nH]c3ccccc23)NC(=O)[C@H](CC(C)C)"
            "NC(=O)[C@H](Cc2ccccc2)NC(=O)[C@@H]2CCCN2C(=O)[C@H]2CCCN2C1=O"));
        bool use_residue_info = false;
        auto monomer_mol = toMonomeric(*mol, use_residue_info);

        // Note that the two last monomers (probably a Proline and an
        // Isoleucine) are missing one chirality each (P on the C alpha,
        // Isoleucine on C beta, and as a result, they don't match the templates
        // from the monomer DB.
        BOOST_CHECK_EQUAL(
            to_string(*monomer_mol, Format::HELM),
            "PEPTIDE1{[dP].P.F.L.W.L.N.K.[O=C(C1CCCN1[*:1])[*:2]]."
            "[CCC(C)[C@H](N[*:1])C(=O)[*:2]]}$PEPTIDE1,PEPTIDE1,"
            "10:R2-1:R1$$$V2.0");
    }
}

BOOST_AUTO_TEST_CASE(Test_annotated_toMonomeric)
{
    auto atomistic_mol =
        RDKit::v2::FileParsers::MolFromPDBFile(testfile_path("1dng.pdb"));
    auto monomer_mol = toMonomeric(*atomistic_mol);

    BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                      "PEPTIDE1{Q.A.P.A.Y.E.E.A.A.E.E.L.A.K.S}$$$$V2.0");
}

BOOST_AUTO_TEST_CASE(Test_toMonomeric)
{
    // More tests validation tests are available in python, these are to ensure
    // memtest is ran
    {
        auto monomer_mol =
            to_rdkit("PEPTIDE1{C.A.A.A.C}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0",
                     Format::HELM);
        auto atomistic_mol = toAtomistic(*monomer_mol);
        BOOST_CHECK_EQUAL(::RDKit::MolToSmiles(*atomistic_mol),
                          "C[C@@H]1NC(=O)[C@H](C)NC(=O)[C@@H](N)CSSC[C@@H](C(="
                          "O)O)NC(=O)[C@H](C)NC1=O");
    }
    {
        auto monomer_mol = to_rdkit("PEPTIDE1{D.E.F.G}|PEPTIDE2{C.E}$PEPTIDE1,"
                                    "PEPTIDE2,2:R3-1:R1$$$V2.0");
        auto atomistic_mol = toAtomistic(*monomer_mol);
        BOOST_CHECK_EQUAL(
            ::RDKit::MolToSmiles(*atomistic_mol),
            "N[C@@H](CC(=O)O)C(=O)N[C@@H](CCC(=O)N[C@@H](CS)C(=O)N[C@@H](CCC(="
            "O)O)C(=O)O)C(=O)N[C@@H](Cc1ccccc1)C(=O)NCC(=O)O");
    }
    {
        // error condition -- invalid monomer
        auto monomer_mol = to_rdkit("PEPTIDE1{F.Y.Z.G.R.L}$$$$V2.0");
        BOOST_CHECK_THROW(toAtomistic(*monomer_mol), std::out_of_range);
    }
    {
        // error condition -- invalid inline SMILES monomer
        auto monomer_mol =
            to_rdkit("CHEM1{[[R1]OCCCCC=C]}$$$$V2.0", Format::HELM);
        BOOST_CHECK_THROW(toAtomistic(*monomer_mol), std::runtime_error);
    }
    {
        // error condition -- A does not have an R3 attachment point
        auto monomer_mol =
            to_rdkit("PEPTIDE1{A.A.A.A.A}$PEPTIDE1,PEPTIDE1,1:R3-5:R3$$$V2.0");
        BOOST_CHECK_THROW(toAtomistic(*monomer_mol), std::runtime_error);
    }
    {
        // error condition -- A/C/G/T are the nitrogenous base thus only have 1
        // attachment point and cannot be in the backbone
        auto monomer_mol = to_rdkit("RNA1{A.C.G.T}$$$$V2.0");
        BOOST_CHECK_THROW(toAtomistic(*monomer_mol), std::runtime_error);
    }
}

BOOST_AUTO_TEST_CASE(Test_toMonomericRNA_AU)
{
    // Test Adenine-Uracil Hydrogen bonds
    auto monomer_mol =
        to_rdkit("RNA1{R(A)P}|RNA2{R(U)P}$RNA1,RNA2,2:pair-2:pair$$$V2.0");
    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol);
    BOOST_CHECK(atomistic_mol->getNumAtoms() == 44);

    std::vector<std::pair<unsigned int, unsigned int>> hbonds{{11, 39},
                                                              {9, 32}};
    for (auto& hbond : hbonds) {
        auto bond =
            atomistic_mol->getBondBetweenAtoms(hbond.first, hbond.second);
        BOOST_CHECK(bond->getBondType() == RDKit::Bond::ZERO);
    }
}

BOOST_AUTO_TEST_CASE(Test_toMonomericRNA_UA_intrapolymer)
{
    // Test Uracil-Adenine Hydrogen bonds intrapolymer
    auto monomer_mol =
        to_rdkit("RNA1{R(U)P.R(A)P}$RNA1,RNA1,2:pair-5:pair$$$V2.0");
    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol);
    BOOST_CHECK(atomistic_mol->getNumAtoms() == 43);

    std::vector<std::pair<unsigned int, unsigned int>> hbonds{{9, 29},
                                                              {16, 31}};
    for (auto& hbond : hbonds) {
        auto bond =
            atomistic_mol->getBondBetweenAtoms(hbond.first, hbond.second);
        BOOST_CHECK(bond->getBondType() == RDKit::Bond::ZERO);
    }
}

BOOST_AUTO_TEST_CASE(Test_toMonomericRNA_GC)
{
    // Test Guanine-Cytosine Hydrogen bonds
    auto monomer_mol =
        to_rdkit("RNA1{R(G)P}|RNA2{R(C)P}$RNA1,RNA2,2:pair-2:pair$$$V2.0");
    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol);
    BOOST_CHECK(atomistic_mol->getNumAtoms() == 45);

    std::vector<std::pair<unsigned int, unsigned int>> hbonds{
        {18, 33}, {19, 40}, {9, 39}};
    for (auto& hbond : hbonds) {
        auto bond =
            atomistic_mol->getBondBetweenAtoms(hbond.first, hbond.second);
        BOOST_CHECK(bond->getBondType() == RDKit::Bond::ZERO);
    }
}

BOOST_AUTO_TEST_CASE(Test_toMonomericRNA_CG_intrapolymer)
{
    // Test Cytosine-Guanine Hydrogen bonds intrapolymer
    auto monomer_mol =
        to_rdkit("RNA1{R(C)P.R(G)P}$RNA1,RNA1,2:pair-5:pair$$$V2.0");
    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol);
    BOOST_CHECK(atomistic_mol->getNumAtoms() == 44);

    std::vector<std::pair<unsigned int, unsigned int>> hbonds{
        {9, 38}, {16, 39}, {15, 29}};
    for (auto& hbond : hbonds) {
        auto bond =
            atomistic_mol->getBondBetweenAtoms(hbond.first, hbond.second);
        BOOST_CHECK(bond->getBondType() == RDKit::Bond::ZERO);
    }
}

BOOST_AUTO_TEST_CASE(Test_toMonomericRNA)
{
    // SHARED-11862: Ensure RNA with interpolymer pair-pair linkages don't throw
    // in toAtomistic
    auto monomer_mol =
        to_rdkit("RNA1{R(A)P.R(G)P.R(C)P.R(U)P.R(C)P.R(C)P.R(C)}|RNA2{R(U)P.R("
                 "G)P.R(G)P.R(G)P.R(G)P.R(A)P.R(G)}$RNA1,RNA2,17:pair-11:pair|"
                 "RNA1,RNA2,20:pair-8:pair|RNA1,RNA2,14:pair-14:pair|RNA1,RNA2,"
                 "11:pair-17:pair|RNA1,RNA2,8:pair-20:pair$$$V2.0");
    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol);
    BOOST_CHECK(atomistic_mol->getNumAtoms() == 296);

    std::vector<std::pair<unsigned int, unsigned int>> hbonds{
        {114, 226}, {121, 227}, {120, 217}, {134, 203}, {141, 204},
        {140, 194}, {94, 249},  {101, 250}, {100, 240}, {81, 265},
        {74, 263},  {54, 294},  {61, 295},  {60, 285}};
    for (auto& hbond : hbonds) {
        auto bond =
            atomistic_mol->getBondBetweenAtoms(hbond.first, hbond.second);
        BOOST_CHECK(bond->getBondType() == RDKit::Bond::ZERO);
    }
}

BOOST_AUTO_TEST_CASE(Test_reordering_residues)
{
    ::RDKit::RWMol monomer_mol;
    addMonomer(monomer_mol, "D", 3, "PEPTIDE1");
    addMonomer(monomer_mol, "C", 1, "PEPTIDE1");
    addMonomer(monomer_mol, "B", 4, "PEPTIDE1");
    addMonomer(monomer_mol, "A", 2, "PEPTIDE1");
    addConnection(monomer_mol, 3, 2);
    addConnection(monomer_mol, 2, 1);
    addConnection(monomer_mol, 1, 0);
    assignChains(monomer_mol);

    BOOST_CHECK_EQUAL(to_string(monomer_mol, Format::HELM),
                      "PEPTIDE1{A.B.C.D}$$$$V2.0");
}

BOOST_AUTO_TEST_CASE(Test_mutate_monomer)
{
    {
        // mutations are based off monomer index, not residue number
        auto monomer_mol = to_rdkit("PEPTIDE1{A.G.C}$$$$V2.0", Format::HELM);
        mutateMonomer(*monomer_mol, 1, "C");
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{A.C.C}$$$$V2.0");
    }
    {
        // interesting example, cyclic peptide mutation
        auto monomer_mol =
            to_rdkit("PEPTIDE1{C.C.[dN].C.S.S.K.L.C.R.D.H.S.R.C.C.[am]}$"
                     "PEPTIDE1,PEPTIDE1,1:R3-9:R3|PEPTIDE1,PEPTIDE1,2:R3-15:R3|"
                     "PEPTIDE1,PEPTIDE1,4:R3-16:R3$$$",
                     Format::HELM);

        // mutating to a multicharacter code should work, nothing is verified
        // with monomer DB
        mutateMonomer(*monomer_mol, 3, "XYZ");
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{C.C.[dN].[XYZ].S.S.K.L.C.R.D.H.S.R.C.C.[am]"
                          "}$PEPTIDE1,PEPTIDE1,1:R3-9:R3|PEPTIDE1,PEPTIDE1,2:"
                          "R3-15:R3|PEPTIDE1,PEPTIDE1,4:R3-16:R3$$$V2.0");

        // note that mutation itself doesn't throw or fix the output structure
        // if you mutate to something invalid (i.e a cysteine to a glycine which
        // would break disulfide bonds)
        mutateMonomer(*monomer_mol, 0, "G");
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{G.C.[dN].[XYZ].S.S.K.L.C.R.D.H.S.R.C.C.[am]"
                          "}$PEPTIDE1,PEPTIDE1,1:R3-9:R3|PEPTIDE1,PEPTIDE1,2:"
                          "R3-15:R3|PEPTIDE1,PEPTIDE1,4:R3-16:R3$$$V2.0");
    }
    {
        // multichain mutation and CHEM/RNA works (but once again, no validation
        // on attachment point usage)
        auto monomer_mol =
            to_rdkit("PEPTIDE1{A.G.C}|RNA1{P.[dR](A)P.[dR](C)}|CHEM1{[XYZ]}$"
                     "PEPTIDE1,RNA1,3:R3-1:R1$$$V2.0",
                     Format::HELM);

        mutateMonomer(*monomer_mol, 3, "Q"); // this is the phosphate linker
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{A.G.C}|RNA1{Q.[dR](A)P.[dR](C)}|CHEM1{[XYZ]"
                          "}$PEPTIDE1,RNA1,3:R3-1:R1$$$V2.0");
        mutateMonomer(*monomer_mol, 4, "R"); // sugar
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{A.G.C}|RNA1{Q.R(A)P.[dR](C)}|CHEM1{[XYZ]}$"
                          "PEPTIDE1,RNA1,3:R3-1:R1$$$V2.0");

        // mutate the CHEM monomer to a SMILES monomer
        mutateMonomer(*monomer_mol, 9, "[C@H](F)(Cl)Br");
        BOOST_CHECK(
            monomer_mol->getAtomWithIdx(9)->getProp<bool>(SMILES_MONOMER));
        BOOST_CHECK_EQUAL(to_string(*monomer_mol, Format::HELM),
                          "PEPTIDE1{A.G.C}|RNA1{Q.R(A)P.[dR](C)}|CHEM1{[[C@H]("
                          "F)(Cl)Br]}$PEPTIDE1,RNA1,3:R3-1:R1$$$V2.0");
    }
    {
        // throws if this isn't a monomer mol
        auto atomistic_mol = RDKit::v2::SmilesParse::MolFromSmiles("CCO");
        BOOST_CHECK_THROW(mutateMonomer(*atomistic_mol, 0, "A"),
                          std::runtime_error);
    }
    {
        // mutating a repetition should throw
        auto monomer_mol = to_rdkit("PEPTIDE1{A'11'}$$$$V2.0", Format::HELM);
        BOOST_CHECK_THROW(mutateMonomer(*monomer_mol, 1, "G"),
                          std::runtime_error);
    }
}

BOOST_DATA_TEST_CASE(
    test_replace_smiles_monomers_with_database_monomers,
    bdata::make(std::vector<std::string>{
        // inline SMILES that are equivalent to a database monomer
        R"(PEPTIDE1{[*N[C@@H](C)C(=O)* |$_R1;;;;;;_R2$|]}$$$$V2.0)",
        R"(PEPTIDE1{A.[[*:2]C(=O)[C@H](C)N([*:1])C].G}$$$$V2.0)",
        R"(PEPTIDE1{[C[C@@H](N*)C(*)=O |$;;;_R1;;_R2;;$|].[O=C(*)[C@@H](C(C)C)N* |$;;_R2;;;;;;_R1;$|].[O=C(*)[C@@H](CC(C)C)N* |$;;_R2;;;;;;;_R1;$|]}$$$$V2.0)",
        R"(RNA1{R(C)[OP([*:1])([*:2])=O]}$$$$V2.0)",
        // inline SMILES that aren't equivalent to any database monomer
        R"(PEPTIDE1{A.[C(=O)[C@H](C)N([*:1])C]}$$$$V2.0)",
        R"(CHEM1{[[*:1]OCCCCC=C]}$$$$V2.0)",
        // no inline SMILES
        R"(PEPTIDE1{A.G.C}$$$$V2.0)",
    }) ^ bdata::make(std::vector<std::string>{
             R"(PEPTIDE1{A}$$$$V2.0)",
             R"(PEPTIDE1{A.[meA].G}$$$$V2.0)",
             R"(PEPTIDE1{[dA].[dV].[dL]}$$$$V2.0)",
             R"(RNA1{R(C)P}$$$$V2.0)",
             R"(PEPTIDE1{A.[C(=O)[C@H](C)N([*:1])C]}$$$$V2.0)",
             R"(CHEM1{[[*:1]OCCCCC=C]}$$$$V2.0)",
             R"(PEPTIDE1{A.G.C}$$$$V2.0)",
         }),
    input_helm, expected_helm)
{
    auto monomer_mol = to_rdkit(input_helm, Format::HELM);
    replaceSmilesMonomersWithDatabaseMonomers(*monomer_mol);
    BOOST_TEST(to_string(*monomer_mol, Format::HELM) == expected_helm);
}

BOOST_AUTO_TEST_CASE(test_replace_smiles_monomers_with_database_monomers_props)
{
    {
        auto monomer_mol =
            to_rdkit("PEPTIDE1{[*N[C@@H](C)C(=O)* |$_R1;;;;;;_R2$|].G}$$$$V2.0",
                     Format::HELM);
        // HELM import alone keeps the inline SMILES monomer
        const auto* monomer = monomer_mol->getAtomWithIdx(0);
        BOOST_TEST(monomer->getProp<bool>(SMILES_MONOMER));

        replaceSmilesMonomersWithDatabaseMonomers(*monomer_mol);
        BOOST_TEST(monomer->getProp<std::string>(ATOM_LABEL) == "A");
        BOOST_TEST(!monomer->getProp<bool>(SMILES_MONOMER));
        BOOST_TEST(monomer->getMonomerInfo()->getResidueName() == "A");
        BOOST_TEST(monomer_mol->getNumBonds() == 1u);
    }
    {
        // atomistic molecules are left unchanged
        auto atomistic_mol = RDKit::v2::SmilesParse::MolFromSmiles("CCO");
        replaceSmilesMonomersWithDatabaseMonomers(*atomistic_mol);
        BOOST_TEST(RDKit::MolToSmiles(*atomistic_mol) == "CCO");
    }
}

BOOST_AUTO_TEST_CASE(Test_sequentialDisulfideBonds)
{
    // Sequential cysteines with a disulfide bond between
    // them should exist in atomistic rep.
    auto monomer_mol = to_rdkit("PEPTIDE1{[dF].C.C.F.G.L.[am]}$"
                                "PEPTIDE1,PEPTIDE1,2:R3-3:R3$$$V2.0");
    auto atomistic_mol = toAtomistic(*monomer_mol);
    BOOST_REQUIRE(atomistic_mol);

    std::unique_ptr<RDKit::ROMol> disulfide_substruct(RDKit::SmilesToMol("SS"));
    auto matches = RDKit::SubstructMatch(*atomistic_mol, *disulfide_substruct);
    BOOST_REQUIRE(matches.size() == 1);
}
