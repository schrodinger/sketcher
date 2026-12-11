#include "schrodinger/rdkit_extensions/monomer_attachment_points.h"

#include <optional>
#include <stdexcept>
#include <string>

#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/RWMol.h>

#include "schrodinger/rdkit_extensions/rgroup.h"

namespace schrodinger::rdkit_extensions
{

std::optional<unsigned int>
get_attachment_point_num_from_atom_label(const RDKit::Atom& atom)
{
    std::string label;
    atom.getPropIfPresent(RDKit::common_properties::atomLabel, label);
    if (label.starts_with("_R")) {
        try {
            const int number = std::stoi(label.substr(2));
            if (number > 0) {
                return static_cast<unsigned int>(number);
            }
        } catch (const std::logic_error&) {
            // The label is not a numbered attachment point.
        }
    }
    return std::nullopt;
}

std::optional<unsigned int> get_attachment_point_num(const RDKit::Atom& atom)
{
    unsigned int number = 0;
    if (atom.getPropIfPresent(RDKit::common_properties::molAtomMapNumber,
                              number) &&
        number > 0) {
        return number;
    }
    if (const auto label_number =
            get_attachment_point_num_from_atom_label(atom)) {
        return label_number;
    }
    if (atom.getAtomicNum() == 0 && atom.getIsotope() > 0) {
        return atom.getIsotope();
    }
    return std::nullopt;
}

void replace_leaving_groups_with_attachment_point_dummies(RDKit::RWMol& mol)
{
    // Adding atoms invalidates atom iterators, so only visit atoms from the
    // input molecule by index.
    const auto input_atom_count = mol.getNumAtoms();
    for (auto atom_idx = 0u; atom_idx < input_atom_count; ++atom_idx) {
        auto* atom = mol.getAtomWithIdx(atom_idx);
        const auto attachment_point_num = get_attachment_point_num(*atom);
        if (!attachment_point_num) {
            continue;
        }

        auto dummy = make_new_r_group(*attachment_point_num);
        // Atom-map numbers mark leaving atoms in database monomer SMILES,
        // including heavy atoms such as the C-terminal oxygen of a peptide.
        // Replace the leaving atom so the dummy bonds directly to the core.
        if (atom->getAtomMapNum() > 0 || atom->getAtomicNum() <= 1) {
            mol.replaceAtom(atom_idx, dummy.get());
            continue;
        }

        // Map numbers were handled above and isotope numbers only count on
        // dummy atoms, so only a CXSMILES label can mark a heavy core atom.
        atom->clearProp(RDKit::common_properties::atomLabel);
        if (atom->getNumExplicitHs() > 0) {
            atom->setNumExplicitHs(atom->getNumExplicitHs() - 1);
        }
        const auto dummy_idx = mol.addAtom(dummy.get());
        mol.addBond(atom_idx, dummy_idx, RDKit::Bond::SINGLE);
    }

    mol.updatePropertyCache(false);
}

} // namespace schrodinger::rdkit_extensions
