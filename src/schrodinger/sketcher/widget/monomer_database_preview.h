#pragma once

#include <QPicture>
#include <QSize>

#include "schrodinger/rdkit_extensions/monomer_database.h"

namespace schrodinger
{
namespace sketcher
{

/// The size of the structure preview when the popup has room for it. The
/// structure is rendered at this size and then scaled to fit the preview.
inline constexpr QSize MONOMER_PREVIEW_SIZE(240, 240);

/**
 * @return The structure with capping groups and atom-map numbers, or a null
 * picture if the SMILES is missing or can't be parsed or rendered
 */
QPicture get_monomer_preview(const rdkit_extensions::MonomerInfo& info);

} // namespace sketcher
} // namespace schrodinger
