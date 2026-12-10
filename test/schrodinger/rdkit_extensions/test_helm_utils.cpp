
#define BOOST_TEST_MODULE rdkit_extensions_helm_utils

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>
#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/RWMol.h>
#include <rdkit/GraphMol/SubstanceGroup.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/helm/to_rdkit.h"
#include "schrodinger/rdkit_extensions/helm/to_string.h"

using helm::helm_to_rdkit;
using helm::rdkit_to_helm;
using schrodinger::rdkit_extensions::extract_helm_polymers;
using schrodinger::rdkit_extensions::get_atoms_in_polymer_chain;
using schrodinger::rdkit_extensions::get_atoms_in_polymer_chains;
using schrodinger::rdkit_extensions::get_interpolymer_connections;
using schrodinger::rdkit_extensions::get_polymer;
using schrodinger::rdkit_extensions::is_polymer_annotation_s_group;
using schrodinger::rdkit_extensions::toMonomerSequence;

namespace bdata = boost::unit_test::data;

using atoms_t = std::vector<unsigned int>;
BOOST_TEST_DONT_PRINT_LOG_VALUE(atoms_t)

BOOST_DATA_TEST_CASE(TestGetAtomsInPolymerChainWithSingleId,
                     bdata::make(std::vector<std::string>{
                         "PEPTIDE1",
                         "PEPTIDE2",
                         "PEPTIDE3",
                     }) ^ bdata::make(std::vector<atoms_t>{
                              {0, 1, 2},
                              {3, 4, 5},
                              {},
                          }),
                     polymer_id, expected_atoms)
{
    std::string input_helm{"PEPTIDE1{A.A.A}|PEPTIDE2{C.C.C}$$$$V2.0"};
    auto mol = helm::helm_to_rdkit(input_helm);
    auto extracted_atoms = get_atoms_in_polymer_chain(*mol, polymer_id);
    BOOST_TEST(extracted_atoms == expected_atoms);
}

BOOST_TEST_DONT_PRINT_LOG_VALUE(std::vector<std::string>)
BOOST_DATA_TEST_CASE(TestGetAtomsInPolymerChainWithMultipleIds,
                     bdata::make(std::vector<std::vector<std::string>>{
                         {"PEPTIDE1"},
                         {"PEPTIDE1", "PEPTIDE1"},
                         {"PEPTIDE2"},
                         {"PEPTIDE1", "PEPTIDE2"},
                         {"PEPTIDE1", "PEPTIDE3"},
                         {"PEPTIDE3"},
                         {},
                     }) ^ bdata::make(std::vector<atoms_t>{
                              {0, 1, 2},
                              {0, 1, 2},
                              {3, 4, 5},
                              {0, 1, 2, 3, 4, 5},
                              {0, 1, 2},
                              {},
                              {},
                          }),
                     polymer_ids, expected_atoms)
{
    std::string input_helm{"PEPTIDE1{A.A.A}|PEPTIDE2{C.C.C}$$$$V2.0"};
    auto mol = helm::helm_to_rdkit(input_helm);
    auto extracted_atoms = get_atoms_in_polymer_chains(*mol, polymer_ids);
    BOOST_TEST(extracted_atoms == expected_atoms);
}

BOOST_AUTO_TEST_CASE(TestAtomisticMolsAreUnsupported)
{
    ::RDKit::ROMol mol;
    BOOST_CHECK_THROW(std::ignore = get_atoms_in_polymer_chain(mol, "TEST"),
                      std::invalid_argument);
    BOOST_CHECK_THROW(std::ignore = get_atoms_in_polymer_chains(mol, {}),
                      std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(TestDisulfideConnectorType)
{
    using schrodinger::rdkit_extensions::ConnectorType;
    using schrodinger::rdkit_extensions::get_connector_type;

    for (const auto& [second_residue, expected_type] :
         std::vector<std::pair<std::string, ConnectorType>>{
             {"C", ConnectorType::PEPTIDE_DISULFIDE},
             {"S", ConnectorType::PEPTIDE_SIDE_CHAIN}}) {
        const auto helm =
            "PEPTIDE1{C." + second_residue + "}$PEPTIDE1,PEPTIDE1,1:R3-2:R3$$$";
        const auto mol = helm_to_rdkit(helm);
        const auto* bond = mol->getBondBetweenAtoms(0, 1);
        BOOST_REQUIRE(bond != nullptr);
        BOOST_CHECK(get_connector_type(bond, true) == expected_type);

        const auto primary_helm = "PEPTIDE1{C}|PEPTIDE2{" + second_residue +
                                  "}$PEPTIDE1,PEPTIDE2,1:R3-1:R3$$$V2.0";
        const auto primary_mol = helm_to_rdkit(primary_helm);
        const auto* primary_bond = primary_mol->getBondBetweenAtoms(0, 1);
        BOOST_REQUIRE(primary_bond != nullptr);
        BOOST_CHECK(get_connector_type(primary_bond, false) == expected_type);
    }
}

// Connector classification treats a named RNA base differently from backbone
// monomers, but an inline SMILES monomer has no named base type.
BOOST_AUTO_TEST_CASE(TestNucleicAcidBaseConnectorType)
{
    using schrodinger::rdkit_extensions::ConnectorType;
    using schrodinger::rdkit_extensions::get_connector_type;

    auto mol = helm_to_rdkit("RNA1{R(A)P}$$$$V2.0");
    const auto* base_bond = mol->getBondBetweenAtoms(0, 1);
    const auto* backbone_bond = mol->getBondBetweenAtoms(0, 2);
    BOOST_REQUIRE(base_bond != nullptr);
    BOOST_REQUIRE(backbone_bond != nullptr);
    BOOST_CHECK(get_connector_type(base_bond, false) ==
                ConnectorType::NA_BACKBONE_TO_BASE);
    BOOST_CHECK(get_connector_type(backbone_bond, false) ==
                ConnectorType::NA_BACKBONE);

    mol->getAtomWithIdx(1)->setProp(::SMILES_MONOMER, true);
    BOOST_CHECK(get_connector_type(base_bond, false) ==
                ConnectorType::NA_BACKBONE);
}

BOOST_AUTO_TEST_CASE(TestGetInterpolymerConnections)
{
    auto mol = helm_to_rdkit("PEPTIDE1{C.C}|PEPTIDE2{C}|PEPTIDE3{C}$"
                             "PEPTIDE1,PEPTIDE1,1:R3-2:R3|"
                             "PEPTIDE1,PEPTIDE2,2:R3-1:R3$$$V2.0");

    const auto connections = get_interpolymer_connections(*mol);
    BOOST_TEST(connections.size() == 3);
    BOOST_TEST(connections.at("PEPTIDE1").size() == 1);
    BOOST_TEST(connections.at("PEPTIDE1").count("PEPTIDE2") == 1);
    BOOST_TEST(connections.at("PEPTIDE2").size() == 1);
    BOOST_TEST(connections.at("PEPTIDE2").count("PEPTIDE1") == 1);
    BOOST_TEST(connections.at("PEPTIDE3").empty());
}

/**
 * Ensure that get_polymer works correctly even if there's a COP substance group
 * that's missing the ANNOTATION and ID properties.
 */
BOOST_DATA_TEST_CASE(TestGetPolymerIgnoresEmptyPolymerAnnotationSGroup,
                     bdata::make(std::vector<bool>{false, true}),
                     create_empty_s_group)
{
    auto mol =
        helm_to_rdkit(R"(PEPTIDE1{A.A.A}"Alpha"|PEPTIDE2{C.C}"Beta"$$$$V2.0)");
    if (create_empty_s_group) {
        RDKit::SubstanceGroup sgroup{mol.get(), "COP"};
        RDKit::addSubstanceGroup(*mol, sgroup);
    }

    const atoms_t expected_peptide1_atoms{0, 1, 2};
    const atoms_t expected_peptide1_bonds{0, 1};
    const auto peptide1 = get_polymer(*mol, "PEPTIDE1");
    BOOST_TEST(peptide1.atoms == expected_peptide1_atoms);
    BOOST_TEST(peptide1.bonds == expected_peptide1_bonds);
    BOOST_TEST(peptide1.annotation == "Alpha");

    const atoms_t expected_peptide2_atoms{3, 4};
    const atoms_t expected_peptide2_bonds{2};
    const auto peptide2 = get_polymer(*mol, "PEPTIDE2");
    BOOST_TEST(peptide2.atoms == expected_peptide2_atoms);
    BOOST_TEST(peptide2.bonds == expected_peptide2_bonds);
    BOOST_TEST(peptide2.annotation == "Beta");
}

BOOST_DATA_TEST_CASE(TestToMonomerSequence,
                     bdata::make(std::vector<std::string>{
                         "PEPTIDE1{A.C.D}$$$$V2.0",
                         "PEPTIDE1{A.[Aib].D}$$$$V2.0",
                         "PEPTIDE1{A.C}|PEPTIDE2{[Aib].E}$$$$V2.0",
                         "PEPTIDE1{A.C}|PEPTIDE2{[Aib].E}$$$$V2.0",
                         "RNA1{R(A)P.[dR](C)P.R(G)}$$$$V2.0",
                         "RNA1{[dR](A)P.[dR](C)P.[dR](T)}$$$$V2.0",
                         "RNA1{R(A)P.R([5meC])P.R(G)}$$$$V2.0",
                         "PEPTIDE1{A.C}|RNA1{R(G)P.R(U)}$$$$V2.0",
                         "PEPTIDE1{A.C}|RNA1{R(G)P.R(U)}$$$$V2.0",
                     }) ^
                         bdata::make(std::vector<std::string>{
                             "PEPTIDE1",
                             "PEPTIDE1",
                             "PEPTIDE1",
                             "PEPTIDE2",
                             "RNA1",
                             "RNA1",
                             "RNA1",
                             "PEPTIDE1",
                             "RNA1",
                         }) ^
                         bdata::make(std::vector<std::string>{
                             "ACD",
                             "AXD",
                             "AC",
                             "XE",
                             "ACG",
                             "ACT",
                             "ANG",
                             "AC",
                             "GU",
                         }),
                     input_helm, polymer_id, expected_sequence)
{
    auto mol = helm_to_rdkit(input_helm);
    BOOST_TEST(toMonomerSequence(*mol, polymer_id) == expected_sequence);
}

BOOST_DATA_TEST_CASE(TestToMonomerSequenceUnsupportedPolymer,
                     bdata::make(std::vector<std::string>{
                         "CHEM1{*}$$$$V2.0",
                         "BLOB1{BEAD}$$$$V2.0",
                     }) ^ bdata::make(std::vector<std::string>{
                              "CHEM1",
                              "BLOB1",
                          }),
                     input_helm, polymer_id)
{
    auto mol = helm_to_rdkit(input_helm);
    BOOST_CHECK_THROW(std::ignore = toMonomerSequence(*mol, polymer_id),
                      std::invalid_argument);
}

BOOST_DATA_TEST_CASE(TestToMonomerSequenceUnlabeledAtom,
                     bdata::make(std::vector<std::string>{
                         "PEPTIDE1{A'3'}$$$$V2.0",
                         "RNA1{R(A)P.R(C)P.(R(T)P)'2'}$$$$V2.0",
                     }) ^ bdata::make(std::vector<std::string>{
                              "PEPTIDE1",
                              "RNA1",
                          }),
                     input_helm, polymer_id)
{
    auto mol = helm_to_rdkit(input_helm);
    BOOST_CHECK_THROW(std::ignore = toMonomerSequence(*mol, polymer_id),
                      std::invalid_argument);
}

BOOST_AUTO_TEST_SUITE(TestPolymerExtraction)

BOOST_AUTO_TEST_CASE(TestAtomisticMol)
{
    ::RDKit::ROMol mol;
    BOOST_CHECK_THROW(std::ignore = extract_helm_polymers(mol, {}),
                      std::invalid_argument);
}

BOOST_DATA_TEST_CASE(TestBadPolymerIds,
                     bdata::make(std::vector<std::string>{"", "UNSUPPORTED"}),
                     polymer_id)
{
    auto mol = helm_to_rdkit(
        "RNA1{[dR](C)P.[dR](A)P}|RNA2{[dR](G)P.[dR](T)P}$$$$V2.0");
    auto extracted_polymers = extract_helm_polymers(*mol, {polymer_id});
    BOOST_TEST(extracted_polymers->getNumAtoms() == 0);
}

BOOST_DATA_TEST_CASE(
    TestExtractionOfPolymers,
    bdata::make(std::vector<std::string>{
        "PEPTIDE1{A'3'}$$$$V2.0",
        "PEPTIDE1{G}|PEPTIDE2{A'3'}$$$$V2.0",
        "RNA1{R(C)P}$$$$V2.0",
        "CHEM1{*}$$$$V2.0",
        "BLOB1{Bead}$$$$V2.0",
        "PEPTIDE1{(X:?+A:5)}$$$$V2.0",
        "CHEM1{*}|CHEM2{*}$$$$V2.0",
        "RNA1{[dR](C)P.[dR](A)P}|RNA2{[dR](G)P.[dR](T)P}$$$$V2.0",
        "PEPTIDE1{A.G.J.K.L}|BLOB1{Bead}$$$$V2.0",
        R"(PEPTIDE1{A'3'}"something here"$$$$V2.0)",
    }) ^ bdata::make(std::vector<std::string>{
             "PEPTIDE1{A'3'}$$$$V2.0",
             "PEPTIDE1{G}$$$$V2.0",
             "RNA1{R(C)P}$$$$V2.0",
             "CHEM1{*}$$$$V2.0",
             "BLOB1{Bead}$$$$V2.0",
             "PEPTIDE1{(X:?+A:5)}$$$$V2.0",
             "CHEM1{*}$$$$V2.0",
             "RNA1{[dR](C)P.[dR](A)P}$$$$V2.0",
             "PEPTIDE1{A.G.J.K.L}|BLOB1{Bead}$$$$V2.0",
             R"(PEPTIDE1{A'3'}"something here"$$$$V2.0)",
         }),
    input_helm, expected_helm)
{
    auto mol = helm_to_rdkit(input_helm);
    auto extracted_polymers =
        extract_helm_polymers(*mol, {"PEPTIDE1", "RNA1", "CHEM1", "BLOB1"});
    BOOST_TEST(expected_helm == rdkit_to_helm(*extracted_polymers));
}

BOOST_DATA_TEST_CASE(
    TestExtractionOfConnections,
    bdata::make(std::vector<std::string>{
        "PEPTIDE1{K.L.C}$PEPTIDE1,PEPTIDE1,3:R2-1:R1$$$V2.0",
        "PEPTIDE1{K.C}|BLOB1{BEAD}$PEPTIDE1,BLOB1,1:R3-?:?$$$V2.0",
        R"(PEPTIDE1{K.C}|BLOB1{BEAD}$PEPTIDE1,BLOB1,1:R3-?:?"Something"$$$V2.0)",
        "PEPTIDE1{K.C}|BLOB2{BEAD}$PEPTIDE1,BLOB2,1:R3-?:?$$$V2.0",
    }) ^
        bdata::make(std::vector<std::string>{
            "PEPTIDE1{K.L.C}$PEPTIDE1,PEPTIDE1,3:R2-1:R1$$$V2.0",
            "PEPTIDE1{K.C}|BLOB1{BEAD}$PEPTIDE1,BLOB1,1:R3-?:?$$$V2.0",
            R"(PEPTIDE1{K.C}|BLOB1{BEAD}$PEPTIDE1,BLOB1,1:R3-?:?"Something"$$$V2.0)",
            "PEPTIDE1{K.C}$$$$V2.0",
        }),
    input_helm, expected_helm)
{
    auto mol = helm_to_rdkit(input_helm);
    auto extracted_polymers =
        extract_helm_polymers(*mol, {"PEPTIDE1", "RNA1", "CHEM1", "BLOB1"});
    BOOST_TEST(expected_helm == rdkit_to_helm(*extracted_polymers));
}

// Polymer groups are dropped from the extracted polymers
BOOST_DATA_TEST_CASE(TestExtractionOfPolymerGroups,
                     bdata::make(std::vector<std::string>{
                         "PEPTIDE1{K.C}|BLOB1{BEAD}$$G1(PEPTIDE1,BLOB1)$$V2.0",
                         "PEPTIDE1{K.C}|BLOB1{BEAD}$$G1(PEPTIDE1+BLOB1)$$V2.0",
                     }) ^ bdata::make(std::vector<std::string>{
                              "PEPTIDE1{K.C}$$$$V2.0",
                              "PEPTIDE1{K.C}$$$$V2.0",
                          }),
                     input_helm, expected_helm)
{
    auto mol = helm_to_rdkit(input_helm);
    auto extracted_polymers = extract_helm_polymers(*mol, {"PEPTIDE1"});
    BOOST_TEST(expected_helm == rdkit_to_helm(*extracted_polymers));
}

// Extended annotations are dropped from the extracted polymers
BOOST_DATA_TEST_CASE(
    TestExtractionOfExtendedAnnotations,
    // clang-format off
    bdata::make(std::vector<std::string>{
        R"(CHEM1{*}|CHEM2{*}$$${"CHEM2":["HELLO"]}$V2.0)",
        R"(CHEM1{*}|CHEM2{*}$$${"CHEM1":["CHEM2"]}$V2.0)",
        R"(CHEM1{*}|CHEM2{*}|CHEM3{*}$$${"KEY":["CHEM2","CHEM3"]}$V2.0)",
        R"(CHEM1{*}|CHEM2{*}$$${")" + ARM_PAIR_KEY + R"(":["CHEM2","CHEM3"]}$V2.0)",
        R"(CHEM1{*}|CHEM2{*}$$${")" + STRAND_PAIR_KEY + R"(":["CHEM2","CHEM3"]}$V2.0)",
        R"(CHEM1{*}|CHEM2{*}$$${"CHEM1": {"CHEM2":"CHEM1"}}$V2.0)",
        }) ^
        bdata::make(std::vector<std::string>{
            R"(CHEM1{*}$$$$V2.0)",
            R"(CHEM1{*}$$$$V2.0)",
            R"(CHEM1{*}$$$$V2.0)",
            R"(CHEM1{*}$$$$V2.0)",
            R"(CHEM1{*}$$$$V2.0)",
            R"(CHEM1{*}$$$$V2.0)",
        }),
    // clang-format on
    input_helm, expected_helm)
{
    auto mol = helm_to_rdkit(input_helm);
    auto extracted_polymers =
        extract_helm_polymers(*mol, {"PEPTIDE1", "RNA1", "CHEM1", "BLOB1"});
    BOOST_TEST(expected_helm == rdkit_to_helm(*extracted_polymers));
}

/**
 * Ensure that we can correctly identify a polymer annotation S-group
 */
BOOST_AUTO_TEST_CASE(TestPolymerAnnotationSGroup)
{
    std::string helm = R"(PEPTIDE1{A.C.D.D.E}"HC"$$$$V2.0)";
    auto mol = helm_to_rdkit(helm);

    auto sgroups = RDKit::getSubstanceGroups(*mol);
    BOOST_TEST(sgroups.size() == 1);
    auto annotation_s_group = sgroups.front();
    BOOST_TEST(is_polymer_annotation_s_group(annotation_s_group));
}

BOOST_AUTO_TEST_SUITE_END()
