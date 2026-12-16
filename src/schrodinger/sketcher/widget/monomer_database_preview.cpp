#include "schrodinger/sketcher/widget/monomer_database_preview.h"

#include <rdkit/GraphMol/RWMol.h>

#include "schrodinger/sketcher/image_generation.h"
#include "schrodinger/sketcher/rdkit/mol_update.h"

namespace schrodinger
{
namespace sketcher
{

/// The largest scale to render a structure at, so that small structures aren't
/// blown up to fill the preview. This limit helps to prevent, e.g., the
/// C-terminal amine from looking wildly out of proportion relative to the
/// non-natural analogs.
static constexpr qreal PREVIEW_MAX_SCALE = 1.25;

QPicture get_monomer_preview(const rdkit_extensions::MonomerInfo& info)
{
    if (!info.smiles) {
        return QPicture();
    }
    auto mol = get_prepared_mol_from_smiles(*info.smiles);
    if (mol == nullptr || mol->getNumAtoms() == 0) {
        return QPicture();
    }
    RenderOptions opts;
    opts.width_height = MONOMER_PREVIEW_SIZE;
    opts.scale = PREVIEW_MAX_SCALE;
    try {
        return get_qpicture(*mol, opts);
    } catch (...) {
        return QPicture();
    }
}

} // namespace sketcher
} // namespace schrodinger
