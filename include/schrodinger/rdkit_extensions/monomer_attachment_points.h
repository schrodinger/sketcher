#pragma once

/**
 * Numbered attachment points in the atomistic structure of a HELM monomer
 * (e.g. a monomer database SMILES or an inline SMILES monomer).
 */

#include "schrodinger/rdkit_extensions/definitions.h"

#include <optional>

namespace RDKit
{
class Atom;
class RWMol;
} // namespace RDKit

namespace schrodinger::rdkit_extensions
{

/**
 * Read a positive attachment point number from a CXSMILES atom label such as
 * "_R3". Return std::nullopt when no positive number can be read.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::optional<unsigned int>
get_attachment_point_num_from_atom_label(const RDKit::Atom& atom);

/**
 * Get an atom's numbered attachment point, if any. Recognize a positive atom
 * map number first, then a CXSMILES "_R#" label, then an isotope number on a
 * dummy atom. Return std::nullopt if none is present.
 */
[[nodiscard]] RDKIT_EXTENSIONS_API std::optional<unsigned int>
get_attachment_point_num(const RDKit::Atom& atom);

/**
 * Represent every numbered attachment point in an atomistic monomer molecule as
 * a dummy atom with a CXSMILES atom label such as "_R1". Attachment points may
 * initially be represented by atom-map numbers, isotope-numbered dummy atoms,
 * or CXSMILES atom labels.
 *
 * Note that this is a lossy conversion: any atom marked as an attachment point
 * by an atom-map number is a leaving atom (e.g. the C-terminal oxygen of a
 * peptide), and it is discarded and replaced by the labeled dummy atom, which
 * bonds directly to the core. A heavy atom marked only with a CXSMILES label is
 * kept, and receives a new bonded dummy atom.
 */
RDKIT_EXTENSIONS_API void
replace_leaving_groups_with_attachment_point_dummies(RDKit::RWMol& mol);

} // namespace schrodinger::rdkit_extensions
