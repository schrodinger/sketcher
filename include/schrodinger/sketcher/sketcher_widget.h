#pragma once

#include <memory>
#include <optional>
#include <unordered_set>
#include <vector>

#include <boost/shared_ptr.hpp>
#include <boost/signals2/connection.hpp>
#include <QSet>
#include <QWidget>
#include <rdkit/Geometry/point.h>

#include "schrodinger/sketcher/definitions.h"
#include "schrodinger/sketcher/public_constants.h"
#include "schrodinger/rdkit_extensions/convert.h"

Q_MOC_INCLUDE("schrodinger/sketcher/rdkit/monomer_analog.h")

class QGraphicsSvgItem;
class QGraphicsSceneMouseEvent;
class QImage;
class QUndoStack;

#ifdef __EMSCRIPTEN__
// Callback invoked by JavaScript after navigator.clipboard.readText() resolves;
// see SketcherWidget::pasteAt() for context.
extern "C" void sketcher_finish_browser_paste(const char* text);
#endif

namespace RDGeom
{
class Point3D;
}

namespace RDKit
{
class Atom;
class Bond;
class ROMol;
class ChemicalReaction;
class SubstanceGroup;
} // namespace RDKit

namespace Ui
{
class SketcherWidgetForm;
}

namespace schrodinger
{

namespace sketcher
{

class AbstractContextMenu;
class AttachmentPointContextMenu;
class AtomContextMenu;
class BackgroundContextMenu;
class BondContextMenu;
class BracketSubgroupContextMenu;
class ModifyAtomsMenu;
class ModifyBondsMenu;
class MolModel;
class MonomerContextMenu;
struct MonomerMutation;
class NonMolecularObject;
class Scene;
class SelectionContextMenu;
class SketcherModel;
struct RenderOptions;
class SketcherSideBar;
enum class ImageFormat;
enum class ModelKey;
enum class SceneSubset;
enum class ColorScheme;
class FileExportDialog;
class FileSaveImageDialog;
class RenderingSettingsDialog;
class ModelObjsByType;

/**
 * Sketcher widget meant for use in LiveDesign and Maestro.
 */
class SKETCHER_API SketcherWidget : public QWidget
{
    Q_OBJECT

    // allow CustomMonomerDialog to customize its embedded SketcherWidget to
    // make sure that the dialog can fit into the Live Design Sketcher frame.
    // However, we want to keep the public API small, so we don't want to
    // publicly expose those customizations options
    friend class CustomMonomerDialog;

  public:
    SketcherWidget(QWidget* parent = nullptr,
                   const InterfaceTypeType interface_type =
                       InterfaceType::ATOMISTIC_OR_MONOMERIC);
    ~SketcherWidget();

    /**
     * @param mol/rxn molecule or reaction to add to the current scene
     */
    void addRDKitMolecule(const RDKit::ROMol& mol);
    void addRDKitReaction(const RDKit::ChemicalReaction& rxn);

    /**
     * @return the sketcher contents as either a RDKit molecule or reaction
     */
    boost::shared_ptr<RDKit::ROMol> getRDKitMolecule() const;
    boost::shared_ptr<RDKit::ChemicalReaction> getRDKitReaction() const;

    /**
     * @param text serialized molecule/reaction to load into the sketcher
     * @param format specified format of the input text
     *
     * @note inline SMILES monomers in the text that are equivalent to a monomer
     * from the monomer database are first converted to that database monomer.
     */
    void addFromString(const std::string& text,
                       rdkit_extensions::Format format =
                           rdkit_extensions::Format::AUTO_DETECT);

    /**
     * @return the sketcher contents in the request serialized format
     */
    std::string getString(rdkit_extensions::Format format) const;

    /**
     * @return the sketcher contents as an image in the requested format
     */
    QByteArray getImageBytes(ImageFormat format) const;

    /**
     * Clear the scene in its entirety
     */
    void clear();

    /**
     * @return true if the scene is empty
     */
    bool isEmpty() const;

    /**
     * Set whether this Sketcher can be used to draw atomistic models (i.e.
     * small molecules), monomeric models, or both
     */
    void setInterfaceType(const InterfaceTypeType interface_type);

    /**
     * Enable select-only mode, which removes the toolbars and limits user
     * interaction to selecting items. This method also activates the specified
     * selection tool, and may be called again when already in select-only mode
     * to change the selection tool.
     */
    void
    activateSelectOnlyMode(const SelectionTool tool = SelectionTool::RECTANGLE);

    /**
     * Set the color scheme, which controls the atom and bond colors as well as
     * the background color.
     */
    void setColorScheme(const ColorScheme color_scheme);

    /**
     * Apply image-generation rendering options to this widget's display model.
     *
     * @param options Rendering options to apply
     */
    void setRenderOptions(const RenderOptions& options);

    /**
     * Set whether the "Load Monomer Database..." menu item and the Monomer
     * Database popup's "Load Database..." (or "Update Database...") link are
     * visible. These should be hidden when the monomer database is supplied by
     * the host application (e.g. from a monomer service).
     */
    void setLoadMonomerDatabaseVisible(const bool visible);

    /**
     * Undoably select or deselect the specified atoms and bonds.
     *
     * @param atoms The atoms to select or deselect
     * @param bonds The bonds to select or deselect
     * @param select_mode Whether to select, deselect, toggle selection, or
     * select-only (i.e. clear the selection and then select)
     *
     * @note If either an attachment point dummy atom or the associated bond are
     * selected (or deselected, etc.), then the other will automatically be
     * selected (or deselected, etc.) as well.
     */
    void select(const QSet<const RDKit::Atom*>& atoms = {},
                const QSet<const RDKit::Bond*>& bonds = {},
                const SelectMode select_mode = SelectMode::SELECT);

    /**
     * Undoably clear all selected atoms, bonds, s-groups, and non-molecular
     * objects.
     */
    void clearSelection();

    /**
     * Undoably select all atoms, bonds, s-groups, and non-molecular objects.
     */
    void selectAll();

    /**
     * @return all atoms that are currently selected in the workspace
     */
    QSet<const RDKit::Atom*> getSelectedAtoms() const;

    /**
     * @return all bonds that are currently selected in the workspace
     */
    QSet<const RDKit::Bond*> getSelectedBonds() const;

    /**
     * Zoom and translate the view such that the workspace contents fill the
     * canvas.
     * @param selection_only If true, zoom and center only the selected objects
     * instead of the entire workspace contents
     */
    void fitToScreen(bool selection_only = false);

    /**
     * Pass the specified keypress to the top bar.  Explicit calls to this
     * method are necessary on Mac to prevent the Maestro window from stealing
     * keypresses.
     */
    bool handleShortcutAction(const QKeySequence& key);

    /**
     * Return the smallest rectangle that covers the entire molecule, as
     * measured in scene coordinates (not pixels).
     */
    QRectF getSceneRect();

  signals:

    /**
     * Emitted when an atom or bond is added to, modified, or removed from the
     * molecule shown in the Sketcher.  This signal is *not* emitted, however,
     * when the two-dimensional coordinates are changed, or when reaction arrows
     * or plus signs are added or removed.
     *
     * In other words, this signal will be emitted when the SMILES string for
     * the molecule changes (but not necessarily emitted when the *reaction*
     * SMILES string changes, since that can be affected by the position of the
     * reaction arrow).
     */
    void moleculeChanged();

    /**
     * Emitted when any of the following happen
     *   - the two-dimensional coordinates of the molecule are changed
     *   - a reaction arrow or a plus sign is added or removed
     *   - the two-dimensional coordinates of the reaction arrow or plus signs
     *     are changed
     *
     * This signal will *not* be emitted when
     *   -  an atom or bond is added to, modified, or removed from the molecule
     *     (Use the moleculeChanged signal to receive notifications for this.)
     *   - selection changes
     *   - the entire molecule is translated or zoomed.  These actions change
     *     the viewport, but have no effect on the coordinates of the molecule
     *     itself.  Note that rotating the entire molecule *does* affect the
     *     coordinates and *will* cause this signal to be emitted
     *   - display options are changed, such as displaying valence errors,
     *     heteroatom colors, or stereocenter labels
     *   - *during* a click-and-drag operation that affects coordinates, such as
     *     rotating the entire molecule, rotating a portion of the molecule, or
     *     translating a portion of the molecule.  Instead, this signal will
     *     be emitted *at the end* of the click-and-drag.
     */
    void representationChanged();

    /**
     * Emitted when the workspace selection changes
     */
    void selectionChanged();

    /**
     * Emitted when the user hovers over an atom, or emitted with nullptr
     * if the user is no longer hovering over an atom.
     */
    void atomHovered(const RDKit::Atom* const atom);

    /**
     * Emitted when the user hovers over a bond, or emitted with nullptr if the
     * user is no longer hovering over a bond.
     */
    void bondHovered(const RDKit::Bond* const bond);

  protected slots:

    /**
     * Copy the contents of the scene to the clipboard and delete the selection
     *
     * @param format The format of the text structure to copy to clipboard
     */
    void cut(rdkit_extensions::Format format);

    /**
     * Copy the contents of the scene to the clipboard.
     *
     * @param format The format of the text structure to copy to clipboard
     * @param subset The portion of the scene structure to copy to clipboard
     */
    void copy(rdkit_extensions::Format format, SceneSubset subset);

    /**
     * Copy the contents of the scene to the clipboard as an image.
     *
     */
    void copyAsImage();

    /**
     * Paste clipboard content into the scene.
     * @param position The position to paste the content at
     * @note In WASM builds, this function may return before the paste is
     * completed. If that occurs, completePaste will be automatically called
     * once the user approves clipboard access.
     */
    void pasteAt(std::optional<QPointF> position);

    void paste();

    /**
     * Import the given text into the scene; optionally clear beforehand
     * depending on the state of the model
     */
    void importText(const std::string& text, rdkit_extensions::Format format);

    /**
     * Present the user with an "Export to File" dialog.
     */
    void showFileExportDialog();

    /**
     * Present the user with a "Save Image" dialog.
     */
    void showFileSaveImageDialog();

    /**
     * Show the rendering settings dialog, which allows the user to change
     * rendering options such as atom colors, bond widths, and background color.
     */
    void showRenderingSettingsDialog();

    /**
     * Show the Edit Atom Properties dialog for the specified atom
     * @param atom The atom to load into the dialog
     * @param set_to_allowed_list Whether to switch the dialog to display an
     * allowed list query
     */
    void showEditAtomPropertiesDialog(const RDKit::Atom* const atom,
                                      const bool set_to_allowed_list);

    /**
     * Show the custom monomer structure editor for the specified monomer.
     */
    void showEditMonomerStructureDialog(const RDKit::Atom* const atom);

    /**
     * Apply a context-menu monomer mutation after warning about lost
     * connections if there are any.
     */
    void mutateMonomersFromContextMenu(std::vector<MonomerMutation> mutations,
                                       QString description);

    /**
     * Updates the watermark on user drawing atoms or deleting all
     * atoms from the scene
     */
    void updateWatermarkVisibilityAndPos();

    /**
     * Swap the watermark SVG to match the current color scheme so it remains
     * legible against both light and dark backgrounds.
     */
    void updateWatermarkArtwork();

    /**
     * Show the substance group bracket dialog.  If the dialog is accepted, a
     * new S-group will be created for the specified atoms.
     */
    void showBracketSubgroupDialogForAtoms(
        const std::unordered_set<const RDKit::Atom*>& atoms);

    /**
     * Show the substance group bracket dialog.  If the dialog is accepted, the
     * specified S-group will be modified.
     */
    void showBracketSubgroupDialogForSGroup(
        const RDKit::SubstanceGroup* const s_group);

  protected:
    /**
     * Widget UI form and layout
     */
    std::unique_ptr<Ui::SketcherWidgetForm> m_ui;

    /**
     * Models and scene owned by the widget
     */
    QUndoStack* m_undo_stack = nullptr;
    MolModel* m_mol_model = nullptr;
    SketcherModel* m_sketcher_model = nullptr;
    Scene* m_scene = nullptr;

    /**
     * Connection to the monomer database change notifications. Declared after
     * the models so that it disconnects before they're destroyed.
     */
    boost::signals2::scoped_connection m_database_connection;

    /**
     * Context menus
     */
    AttachmentPointContextMenu* m_attachment_point_context_menu = nullptr;
    AtomContextMenu* m_atom_context_menu = nullptr;
    BondContextMenu* m_bond_context_menu = nullptr;
    SelectionContextMenu* m_selection_context_menu = nullptr;
    BracketSubgroupContextMenu* m_sgroup_context_menu = nullptr;
    BackgroundContextMenu* m_background_context_menu = nullptr;
    MonomerContextMenu* m_monomer_context_menu = nullptr;

    /**
     * Dialogs
     */
    FileExportDialog* m_file_export_dialog = nullptr;
    FileSaveImageDialog* m_file_save_image_dialog = nullptr;
    RenderingSettingsDialog* m_rendering_settings_dialog = nullptr;

    /**
     * Watermark centered in the Scene; only shown when no atoms are present
     */
    QGraphicsSvgItem* m_watermark_item = nullptr;

    /**
     * We cache a copy of the MolModel molecule so that the atoms/bonds returned
     * from, e.g., getSelectedAtom() will belong to the molecule returned by
     * getRDKitMolecule()
     */
    mutable boost::shared_ptr<RDKit::ROMol> m_copy_of_mol_model_mol = nullptr;

    /**
     * Methods for getting and setting the system clipboard. These methods are
     * overriden in the unit test since using the real clipboard can lead to
     * intermittent failures on buildbot. The optional `binary` payload is
     * stashed under a sketcher-private MIME type and preferred on paste.
     *
     * @note getClipboardContents() always return an empty string on WASM
     * builds. Use sketcher_start_browser_clipboard_read() instead.
     */
    virtual std::string getClipboardContents() const;
    virtual void setClipboardContents(std::string text,
                                      std::string binary) const;
    virtual void setClipboardImage(const QImage& image) const;

    /**
     * Perform the actual paste of clipboard text into the scene at the given
     * position. This is normally called from pasteAt(), but may be called
     * separately in WASM builds if the user needs to approve the clipboard
     * access, in which case it will be called automatically from a JavaScript
     * callback.
     */
    void completePaste(std::string text, std::optional<QPointF> position);

#ifdef __EMSCRIPTEN__
    // pasteAt() stashes paste state in a translation-unit-local pointer and
    // kicks off navigator.clipboard.readText(); this friend completes the
    // paste from the Promise's .then() callback on a fresh wasm stack.
    friend void ::sketcher_finish_browser_paste(const char* text);
#endif

    /**
     *  Connects slots to the model and various widget tool bars
     */
    void connectTopBarSlots();
    void connectSideBarSlots();
    void connectContextMenu(const AttachmentPointContextMenu& menu);
    void connectContextMenu(const ModifyAtomsMenu& menu);
    void connectContextMenu(const ModifyBondsMenu& menu);
    void connectContextMenu(const SelectionContextMenu& menu);
    void connectContextMenu(const BracketSubgroupContextMenu& menu);
    void connectContextMenu(const BackgroundContextMenu& menu);
    void connectContextMenu(const MonomerContextMenu& menu);

    /**
     * Show the relevant context menu given some combination of atoms, bonds,
     * and sgroups as emitted by the scene.  (Refer to the
     * applyModelValuePingToTargets docstring for an explanation of
     * secondary_connections.)
     */
    void showContextMenu(
        QGraphicsSceneMouseEvent* event,
        const std::unordered_set<const RDKit::Atom*>& atoms,
        const std::unordered_set<const RDKit::Bond*>& bonds,
        const std::unordered_set<const RDKit::Bond*>& secondary_connections,
        const std::unordered_set<const RDKit::SubstanceGroup*>& sgroups,
        const std::unordered_set<const NonMolecularObject*>&
            non_molecular_objects,
        const RDKit::Atom* primary_atom = nullptr);

    /**
     * Pick the appropriate context menu for a given selection. Pure routing —
     * no side effects. Returns nullptr when the selection has no menu (e.g.
     * a non-molecular object). Exposed for unit testing the routing logic.
     */
    AbstractContextMenu* chooseContextMenu(
        const std::unordered_set<const RDKit::Atom*>& filtered_atoms,
        const std::unordered_set<const RDKit::Bond*>& filtered_bonds,
        const std::unordered_set<const RDKit::Bond*>& secondary_connections,
        const std::unordered_set<const RDKit::SubstanceGroup*>& sgroups,
        const std::unordered_set<const NonMolecularObject*>&
            non_molecular_objects,
        bool only_attachment_points);

    /**
     * Show or hide the toolbars
     */
    void setToolbarsVisible(const bool visible);

    /**
     * Show or hide the atomistic/monomeric interface toggle.
     */
    void setInterfaceToggleVisible(const bool visible);

    /**
     * Add a widget below the View, alongside the side bar. The widget is
     * reparented to this SketcherWidget.
     */
    void addWidgetBelowView(QWidget* widget);

    /**
     * @return the side bar, for dialog layout customization
     */
    const SketcherSideBar* getSideBar() const;

    /**
     * Override QWidget methods to handle keystrokes
     */
    void keyPressEvent(QKeyEvent* event) override;

    /**
     * Update the SketcherModel when handling a keyboard shortcut
     *
     * @param has_targets whether this shortcut will operate on a specific
     * subset of model objects
     * @param kv_pair SketcherModel key and value to set if there is currently
     * no workspace selection, and to apply to targets if has_targets is true
     * @param kv_pairs additional SketcherModel keys and values to set if there
     * is currently no workspace selection. If there is a selection, only
     * MONOMER_TOOL_TYPE (if present) will be set, which switches the side bar
     * page without switching tools.
     * @param targets the model objects to apply kv_pair to
     */
    void updateModelForKeyboardShortcut(
        const bool has_targets, const std::pair<ModelKey, QVariant>& kv_pair,
        std::unordered_map<ModelKey, QVariant> kv_pairs,
        const ModelObjsByType& targets);

    /**
     * Process keyboard shortcuts that are common to all input modes (atomistic,
     * amino acid, and nucleic acid)
     *
     * @param event the key press event to be handled
     * @param cursor_pos the current cursor position
     * @param targets the model objects that the key press should operate on
     * @return whether the key press was handled
     */
    bool handleCommonKeyboardShortcuts(QKeyEvent* event,
                                       const QPointF& cursor_pos,
                                       const ModelObjsByType& targets);

    /**
     * Process keyboard shortcuts when the atomistic tools are active
     *
     * @note see handleCommonKeyboardShortcuts for param documentation
     */
    bool handleAtomisticKeyboardShortcuts(QKeyEvent* event,
                                          const QPointF& cursor_pos,
                                          const ModelObjsByType& targets);

    /**
     * Process keyboard shortcuts when the monomeric tools are active. If the
     * selected or hovered monomers are all amino acids or all nucleic acids,
     * then the key press is interpreted for that type of monomer, and the side
     * bar is switched to the matching page if needed. Otherwise, the key press
     * is interpreted for the current side bar page.
     *
     * @note see handleCommonKeyboardShortcuts for param documentation
     */
    bool handleMonomericKeyboardShortcuts(QKeyEvent* event,
                                          const QPointF& cursor_pos,
                                          const ModelObjsByType& targets);

    /**
     * Process keyboard shortcuts when the monomeric amino acid tools are active
     *
     * @note see handleCommonKeyboardShortcuts for param documentation
     */
    bool handleAminoAcidKeyboardShortcuts(QKeyEvent* event,
                                          const QPointF& cursor_pos,
                                          const ModelObjsByType& targets);
    /**
     * Process keyboard shortcuts when the monomeric nucleic acid tools are
     * active. Note that the keyboard shortcuts have slightly different effects
     * depending on whether a full nucleotide tool or a monomer tool is active.
     * If a full nucleotide tool is active, the keyboard shortcuts will update
     * the sugar/base/phosphate of the full nucleotide tool. If a monomer tool
     * is active, the keyboard shortcuts will switch to a different monomer
     * tool.
     *
     * @note see handleCommonKeyboardShortcuts for param documentation
     */
    bool handleNucleicAcidKeyboardShortcuts(QKeyEvent* event,
                                            const QPointF& cursor_pos,
                                            const ModelObjsByType& targets);

    /**
     * Respond to the user clicking on a toolbar button when there is a
     * selection present.  Note that this method is called whenever the user
     * clicks on a tool button, but it's a no-op unless a selection is present.
     *
     * @param key The SketcherModel key associated with the button that was
     * clicked
     * @param value The current SketcherModel value for key
     */
    void onModelValuePinged(ModelKey key, QVariant value);

    /**
     * Respond to a value changing in the model
     * @param color The new SketcherModel background color
     */
    void onBackgroundColorChanged(const QColor& color);

    /**
     * Apply the specified SketcherModel operation to the given targets (i.e.
     * atoms, bonds, etc)
     *
     * @param key The SketcherModel key that corresponds to the action to take
     * @param value The SketcherModel value for key
     * @param atoms The atoms, if any, to apply the action to
     * @param bonds The bonds, if any, to apply the action to
     * @param secondary_connections The secondary connections, if any, to apply
     * the action to. Secondary connections, which are only found in monomeric
     * models, occur when there is more than one connection between two monomers
     * (e.g. neighboring cysteines additionally joined by a disulfide bond).
     * RDKit does not allow more than one bond between two atoms, so a single
     * bond object must represent both connections.
     * @param sgroups The substance groups, if any, to apply the action to
     * @param non_molecular_objects The non-molecular objects (e.g. a reaction
     * arrow or plus sign), if any, to apply the action to
     */
    void applyModelValuePingToTargets(
        const ModelKey key, const QVariant value,
        const std::unordered_set<const RDKit::Atom*> atoms,
        const std::unordered_set<const RDKit::Bond*> bonds,
        const std::unordered_set<const RDKit::Bond*> secondary_connections,
        const std::unordered_set<const RDKit::SubstanceGroup*> sgroups,
        const std::unordered_set<const NonMolecularObject*>
            non_molecular_objects);

    /**
     * Emit the corresponding signal when the user hovers over an atom or bond.
     * Note that SketcherWidget::atomHovered and bondHovered are emitted with a
     * *copy* of the hovered atom or bond, not the actual MolModel atom/bond,
     * since Python won't respect the constness of the pointer.
     */
    void onAtomHovered(const RDKit::Atom* atom);
    void onBondHovered(const RDKit::Bond* bond);

    void onMolModelChanged(const bool molecule_changed);

    /**
     * Attempt to add the given text to the MolModel instance. See
     * add_mol_or_reaction_to_mol_model in mol_model.h for param documentation.
     *
     * @note Any inline SMILES monomers that are equivalent to a monomer from
     * the monomer database are replaced with that database monomer.
     *
     * @throw std::exception in any of the following scenarios:
     *   - the text cannot be interpretted as the specified format
     *   - the text specifies an atomistic/monomeric model and this
     *     SketcherWidget only allows monomeric/atomistic models
     *   - the text specifies an atomistic/monomeric model and this
     *     SketcherWidget already contains a monomeric/atomistic model
     */
    void addTextToMolModel(
        const std::string& text,
        const rdkit_extensions::Format format =
            rdkit_extensions::Format::AUTO_DETECT,
        const std::optional<RDGeom::Point3D> position = std::nullopt,
        const bool recenter_view = true);
};

} // namespace sketcher
} // namespace schrodinger
