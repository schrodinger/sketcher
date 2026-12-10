/**
 * Helpers for C++ tests that use the custom monomer button and dialog.
 */

#pragma once

#include <string>

#include <boost/test/unit_test.hpp>
#include <QAction>
#include <QMenu>
#include <QWidget>

#include "schrodinger/rdkit_extensions/monomer_mol.h"
#include "schrodinger/sketcher/dialog/custom_monomer_dialog.h"
#include "schrodinger/sketcher/widget/custom_monomer_button.h"

namespace schrodinger
{
namespace sketcher
{

/**
 * Open the custom monomer dialog from the custom monomer button in the given
 * widget (e.g. a MonomerToolWidget), accept the given structure in it, and
 * then delete the dialog
 * @param widget The widget that contains the custom monomer button
 * @param smiles The structure to accept
 * @param chain_type The chain type to accept the structure as
 */
inline void accept_custom_monomer(QWidget& widget, const std::string& smiles,
                                  const rdkit_extensions::ChainType chain_type)
{
    auto* button = widget.findChild<CustomMonomerButton*>("custom_monomer_btn");
    BOOST_REQUIRE(button != nullptr);
    auto* menu = button->findChild<QMenu*>();
    BOOST_REQUIRE(menu != nullptr);
    menu->actions()[0]->trigger();
    auto* dialog = button->findChild<CustomMonomerDialog*>();
    BOOST_REQUIRE(dialog != nullptr);
    emit dialog->customMonomerAccepted(smiles, chain_type);
    delete dialog;
}

} // namespace sketcher
} // namespace schrodinger
