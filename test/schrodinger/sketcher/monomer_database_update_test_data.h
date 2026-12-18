/**
 * Test data for updating the monomers in a molecule after the custom monomer
 * database is replaced
 */

#pragma once

#include <string_view>

namespace schrodinger
{
namespace sketcher
{

/**
 * The custom monomers before the update, which contains 5 monomers
 */
constexpr std::string_view OLD_CUSTOM_MONOMERS_JSON = R"json([
    {
      "symbol":"Moved", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(Cl)(Cl)C[*:2]", "name":"Moved",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Reused", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(Br)(Br)C[*:2]", "name":"Reused",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Removed", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(I)(I)C[*:2]", "name":"Removed",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Same", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(F)(F)C[*:2]", "name":"Same",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"MyAla", "polymer_type":"PEPTIDE", "natural_analog":"A",
      "smiles":"C[C@H](N[H:1])C(=O)[OH:2]", "name":"My alanine",
      "monomer_type":"Backbone", "author":"test"
    }
])json";

/**
 * The custom monomers after the update, which contains 6 monomers. Compared
 * to OLD_CUSTOM_MONOMERS_JSON:
 *  - Moved's structure is now named Moved2
 *  - Reused's structure is now named Reused2, and Reused now names a different
 *    structure
 *  - Removed's structure is no longer in the database
 *  - Same is unchanged
 *  - MyAla's SMILES is written differently but is equivalent. Note that A is
 *    the preferred monomer for this structure.
 *  - Inline names the structure of INLINE_SMILES
 */
constexpr std::string_view NEW_CUSTOM_MONOMERS_JSON = R"json([
    {
      "symbol":"Moved2", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(Cl)(Cl)C[*:2]", "name":"Moved2",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Reused", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CCC(Br)(Br)CC[*:2]", "name":"Reused",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Reused2", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(Br)(Br)C[*:2]", "name":"Reused2",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Same", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CC(F)(F)C[*:2]", "name":"Same",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"Inline", "polymer_type":"CHEM", "natural_analog":"",
      "smiles":"[*:1]CCC(F)(F)CC[*:2]", "name":"Inline",
      "monomer_type":"Undefined", "author":"test"
    },
    {
      "symbol":"MyAla", "polymer_type":"PEPTIDE", "natural_analog":"A",
      "smiles":"[1*]N[C@@H](C)C(=O)[2*]", "name":"My alanine",
      "monomer_type":"Backbone", "author":"test"
    }
])json";

/**
 * An inline SMILES monomer that isn't in OLD_CUSTOM_MONOMERS_JSON but is in
 * NEW_CUSTOM_MONOMERS_JSON (as Inline), written differently than in the
 * database
 */
constexpr std::string_view INLINE_SMILES = "C(CC[*:2])(F)(F)CC[*:1]";

/**
 * A molecule that uses every monomer from OLD_CUSTOM_MONOMERS_JSON, along
 * with INLINE_SMILES and a core monomer. The atoms are, in order: Moved,
 * Reused, Removed, Same, INLINE_SMILES, MyAla, A, and MyAla.
 */
constexpr std::string_view MONOMER_DATABASE_UPDATE_HELM =
    "CHEM1{[Moved]}|CHEM2{[Reused]}|CHEM3{[Removed]}|CHEM4{[Same]}|"
    "CHEM5{[C(CC[*:2])(F)(F)CC[*:1]]}|"
    "PEPTIDE1{[MyAla].A.[MyAla]}$$$$V2.0";

} // namespace sketcher
} // namespace schrodinger
