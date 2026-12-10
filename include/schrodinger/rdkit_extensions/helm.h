#pragma once

#include "schrodinger/rdkit_extensions/definitions.h"
#include "schrodinger/rdkit_extensions/polymer_group.h"

#include <boost/shared_ptr.hpp>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

const std::string ANNOTATION{"ANNOTATION"};
const std::string LINKAGE{"attachmentPoints"};
const std::string ATOM_LABEL{"atomLabel"};
const std::string SUPPLEMENTARY_INFORMATION{"SUPPLEMENTARY_INFORMATION"};
const std::string BRANCH_LINKAGE{"R3-R1"};
const std::string BACKBONE_LINKAGE{"R2-R1"};
const std::string PEPTIDE_SIDE_CHAIN_LINKAGE{"R3-R3"};
const std::string HYDROGEN_BOND_LINKAGE{"pair-pair"};
const std::string HELM_MODEL{"HELM_MODEL"};
const std::string MONOMER_LIST{"MONOMER_LIST"};
const std::string UNKNOWN_MONOMER{"UNKNOWN_MONOMER"};
const std::string REPETITION_DUMMY_ID{"REPETITION_DUMMY_ID"};
const std::string CANONICAL_SMILES{"CANONICAL_SMILES"};

// NOTE: These are to allow replacement of the python api
const std::string BRANCH_MONOMER{"isBranchMonomer"};
const std::string SMILES_MONOMER{"isSmilesMonomer"};
const std::string CUSTOM_BOND{"customBond"};
const std::string EXTENDED_ANNOTATIONS{"extended_annotations"};

const std::string ARM_PAIR_KEY{"Antibody arms"};
const std::string STRAND_PAIR_KEY{"Double Helix"};

const std::string ST_TO_MOL_MONOMERIC_MAPPING{"stToMolMonomericMapping"};

// Properties excluded from CopyMolProperties - these are
// representation-specific and should be regenerated during conversions rather
// than copied
const std::vector<std::string> PRIVATE_PROPERTIES = {
    // RDKit internal metadata
    "_CoarseGrain",
    "_CXSMILES_Data",
    "_MolFileComments",
    "_MolFileInfo",

    // HELM representation properties
    ANNOTATION,
    SUPPLEMENTARY_INFORMATION,
    HELM_MODEL,
    ST_TO_MOL_MONOMERIC_MAPPING,

    // Structural pairing metadata
    EXTENDED_ANNOTATIONS,
    ARM_PAIR_KEY,
    STRAND_PAIR_KEY,
};

namespace RDKit
{
class ROMol;
class RWMol;
class Atom;
class Bond;
class SubstanceGroup;
} // namespace RDKit

namespace schrodinger
{
namespace rdkit_extensions
{

/**
 * Atom and bond indices for one HELM polymer in its owning molecule, together
 * with its optional annotation. The indices are valid only while that molecule
 * exists and its atom and bond order is unchanged.
 */
struct Chain {
    std::vector<unsigned int> atoms;
    std::vector<unsigned int> bonds;
    std::string annotation;
    // std::string polymer_id;
};

using PolymerConnections = std::map<std::string, std::set<std::string>>;

/** Return whether mol carries the HELM_MODEL marker. */
[[nodiscard]] RDKIT_EXTENSIONS_API bool isMonomeric(const RDKit::ROMol& mol);

/**
 * Return atom indices belonging to polymer_id, including repetition dummy
 * atoms assigned to that polymer. Indices follow molecule atom order.
 * @throws std::invalid_argument if mol is not a HELM monomer molecule.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::vector<unsigned int>
get_atoms_in_polymer_chain(const RDKit::ROMol& mol,
                           const std::string& polymer_id);

/**
 * Return atom indices belonging to any of polymer_ids, including their
 * repetition dummy atoms. Indices follow molecule atom order; duplicate
 * polymer IDs do not duplicate atoms in the result.
 * @throws std::invalid_argument if mol is not a HELM monomer molecule.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::vector<unsigned int>
get_atoms_in_polymer_chains(const RDKit::ROMol& mol,
                            const std::vector<std::string>& polymer_ids);

/**
 * Copy the selected polymers into a new HELM monomer molecule. Bonds to
 * unselected polymers are omitted. HELM supplementary information, including
 * polymer groups and extended annotations, is removed from the copy; other
 * substance groups are preserved.
 * @throws std::invalid_argument if mol is not a HELM monomer molecule.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API boost::shared_ptr<RDKit::RWMol>
extract_helm_polymers(const RDKit::ROMol& mol,
                      const std::vector<std::string>& polymer_ids);

/** Extract one polymer using the same rules as extract_helm_polymers(). */
[[nodiscard]] RDKIT_EXTENSIONS_API boost::shared_ptr<RDKit::RWMol>
extract_helm_polymer(const RDKit::ROMol& mol, const std::string& polymer_id);

/**
 * Return a monomer atom's HELM polymer ID from its PDB residue chain ID.
 * @throws std::runtime_error if the atom has no monomer information.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::string
get_polymer_id(const ::RDKit::Atom* atom);

enum class ConnectorType {
    CHEM,
    PEPTIDE_LINEAR,
    PEPTIDE_BRANCHING,
    PEPTIDE_DISULFIDE,
    PEPTIDE_SIDE_CHAIN,
    H_BOND,
    NA_BACKBONE,
    NA_BACKBONE_TO_BASE
};

/**
 * Classify a monomer connection. A bond can carry two separate monomer
 * connections: in that scenario, LINKAGE describes the primary one, and
 * CUSTOM_BOND describes the secondary one. CHEM takes precedence over peptide
 * connections, while peptide takes precedence over nucleic acid connections.
 * @param is_secondary_connection select CUSTOM_BOND when the bond represents
 * two connections; otherwise classify its primary LINKAGE.
 * @throws std::runtime_error if a non-hydrogen-bond endpoint has no monomer
 * information.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API ConnectorType
get_connector_type(const ::RDKit::Bond* bond, bool is_secondary_connection);

/**
 * Return whether each end of a monomer connection needs an arrowhead. The
 * secondary flag selects CUSTOM_BOND instead of LINKAGE when one RDKit bond
 * represents two HELM connections.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::pair<bool, bool>
does_connector_have_arrowheads(const ::RDKit::Bond* bond,
                               bool is_secondary_connection);

/** Return arrowhead placement when the connector type is already known. */
[[nodiscard]] RDKIT_EXTENSIONS_API std::pair<bool, bool>
does_connector_have_arrowheads(const ::RDKit::Bond* bond,
                               ConnectorType connector_type);

/**
 * Return the monomer's PDB residue number.
 * @throws std::runtime_error if the atom has no monomer information.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API unsigned int
get_residue_number(const ::RDKit::Atom* atom);

/** Return whether atom is a repetition dummy in a HELM monomer molecule. */
[[nodiscard]] RDKIT_EXTENSIONS_API bool
is_dummy_atom(const ::RDKit::Atom* atom);

/**
 * Connections (in the HELM context) are bonds that are written in the
 * connection section of a HELM string. These are bonds that either connect
 * two polymers together or complete a loop in a polymer.
 *
 * In order to call this function, chain and residue information needs to be
 * assigned to the atoms. If this CG molecule was not created using the HELM
 * parser, assign_chains needs to be called first.
 *
 * @param monomer_mol monomeric molecule to extract connections from
 * @return All 'connection' bonds that will be in the connection section of
 * a HELM string
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::vector<unsigned int>
get_connections(const ::RDKit::ROMol& monomer_mol);

/**
 * Return the inter-polymer HELM connection graph keyed by polymer ID.
 * Polymers without inter-polymer connections are included with no neighbors.
 *
 * Example map where peptide1 and peptide2 are connected and peptide3 is not:
 * {
 *  'PEPTIDE1': {'PEPTIDE2'},
 *  'PEPTIDE2': {'PEPTIDE1'},
 *  'PEPTIDE3': {}
 * }
 *
 */
[[nodiscard]] RDKIT_EXTENSIONS_API PolymerConnections
get_interpolymer_connections(const ::RDKit::ROMol& monomer_mol);

/**
 * Return unique polymer IDs in first-appearance order, excluding repetition
 * dummy atoms.
 */
std::vector<std::string>
    RDKIT_EXTENSIONS_API get_polymer_ids(const RDKit::ROMol& monomer_mol);

/**
 * Return one polymer's atom indices in residue-number order, its internal bond
 * indices, and its annotation. Repetition dummy atoms and their bonds are
 * excluded. The annotation is empty when no matching S-group exists.
 */
Chain RDKIT_EXTENSIONS_API get_polymer(const RDKit::ROMol& monomer_mol,
                                       std::string_view polymer_id);

/**
 * Get the one-letter sequence of a linear peptide or nucleic acid polymer.
 *
 * For a peptide, each monomer gives its label if it is one character,
 * otherwise X: PEPTIDE1{A.[Aib].D} gives AXD.
 *
 * For a nucleic acid (HELM labels both RNA and DNA as RNA), only the
 * nucleobases are written, with N for a base whose label isn't one character;
 * sugars and phosphates are left out: RNA1{R(A)P.[dR](C)P.R(G)} gives ACG.
 *
 * @param monomer_mol monomeric molecule containing the polymer
 * @param polymer_id ID of the polymer, e.g. PEPTIDE1 or RNA1
 * @return the one-letter sequence of the polymer
 * @throws std::invalid_argument if the polymer is not a PEPTIDE or RNA polymer,
 * or if an atom in it has no monomer label, as for the placeholder atoms added
 * for a repetition at the start or end of a polymer
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::string
toMonomerSequence(const RDKit::ROMol& monomer_mol,
                  const std::string& polymer_id);

/**
 * Get the HELM supplementary info substance group
 *
 * @param cg_mol coarse grain molecule
 * @return a pointer to the supplementary info substance group if one exists
 */
[[nodiscard]] RDKIT_EXTENSIONS_API const RDKit::SubstanceGroup*
get_supplementary_info(const RDKit::ROMol& cg_mol);

/**
 * @return whether the given substance group contains HELM supplementary info
 */
[[nodiscard]] RDKIT_EXTENSIONS_API bool
is_supplementary_information_s_group(const RDKit::SubstanceGroup& sgroup);

/**
 * @return whether the given substance group contains a polymer annotation
 */
[[nodiscard]] RDKIT_EXTENSIONS_API bool
is_polymer_annotation_s_group(const RDKit::SubstanceGroup& sgroup);

/**
 * Get the HELMV2.0 string of the extended annotations
 *
 * @param mol coarse grain molecule
 * @return the extended annotations json string
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::string
get_extended_annotations(const ::RDKit::ROMol& mol);

} // namespace rdkit_extensions
} // namespace schrodinger
