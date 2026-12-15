#include "schrodinger/sketcher/widget/monomer_tool_widget.h"

#include <array>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <boost/assign.hpp>

#include <QButtonGroup>
#include <QMetaObject>
#include <QToolButton>

#include "schrodinger/rdkit_extensions/monomer_database.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h" // ChainType
#include "schrodinger/sketcher/model/monomer_database_filter.h"
#include "schrodinger/sketcher/model/sketcher_model.h"
#include "schrodinger/sketcher/rdkit/monomer_analog.h"
#include "schrodinger/sketcher/sketcher_css_style.h"
#include "schrodinger/sketcher/ui/ui_monomer_tool_widget.h"
#include "schrodinger/sketcher/widget/custom_monomer_button.h"
#include "schrodinger/sketcher/widget/custom_nucleotide_popup.h"
#include "schrodinger/sketcher/widget/monomer_database_last_used_button.h"
#include "schrodinger/sketcher/widget/monomer_database_popup.h"
#include "schrodinger/sketcher/widget/tool_button_with_popup.h"
#include "schrodinger/sketcher/widget/modular_tool_button.h"
#include "schrodinger/sketcher/widget/monomer_symbol_popup.h"
#include "schrodinger/sketcher/widget/nucleotide_popup.h"
#include "schrodinger/sketcher/widget/widget_utils.h"

namespace schrodinger
{
namespace sketcher
{

MonomerToolWidget::MonomerToolWidget(QWidget* parent) :
    AbstractDrawToolWidget(parent)
{
    ui.reset(new Ui::MonomerToolWidget());
    ui->setupUi(this);

    for (auto* btn_group :
         {ui->amino_monomer_group, ui->nucleic_monomer_group}) {
        for (auto* btn : btn_group->buttons()) {
            if (auto* btn_with_popup =
                    dynamic_cast<ToolButtonWithPopup*>(btn)) {
                // make sure that we call the subclass's version of
                // setStyleSheet, since it's overriden but not virtual
                btn_with_popup->setStyleSheet(ATOM_ELEMENT_OR_MONOMER_STYLE);
            } else {
                btn->setStyleSheet(ATOM_ELEMENT_OR_MONOMER_STYLE);
            }
        }
    }
    ui->unk_btn->setStyleSheet(UNKNOWN_MONOMER_STYLE);
    ui->na_n_btn->setStyleSheet(UNKNOWN_MONOMER_STYLE);

    using ButtonAminoAcidBimapType =
        boost::bimap<QAbstractButton*, AminoAcidTool>;
    using ButtonNucleicAcidBimapType =
        boost::bimap<QAbstractButton*, NucleicAcidTool>;
    // clang-format off
    m_button_amino_acid_bimap =
        boost::assign::list_of<ButtonAminoAcidBimapType::relation>
            (ui->ala_btn, AminoAcidTool::ALA)
            (ui->arg_btn, AminoAcidTool::ARG)
            (ui->asn_btn, AminoAcidTool::ASN)
            (ui->asp_btn, AminoAcidTool::ASP)
            (ui->cys_btn, AminoAcidTool::CYS)
            (ui->gln_btn, AminoAcidTool::GLN)
            (ui->glu_btn, AminoAcidTool::GLU)
            (ui->gly_btn, AminoAcidTool::GLY)
            (ui->his_btn, AminoAcidTool::HIS)
            (ui->ile_btn, AminoAcidTool::ILE)
            (ui->leu_btn, AminoAcidTool::LEU)
            (ui->lys_btn, AminoAcidTool::LYS)
            (ui->met_btn, AminoAcidTool::MET)
            (ui->phe_btn, AminoAcidTool::PHE)
            (ui->pro_btn, AminoAcidTool::PRO)
            (ui->ser_btn, AminoAcidTool::SER)
            (ui->thr_btn, AminoAcidTool::THR)
            (ui->trp_btn, AminoAcidTool::TRP)
            (ui->tyr_btn, AminoAcidTool::TYR)
            (ui->val_btn, AminoAcidTool::VAL)
            (ui->unk_btn, AminoAcidTool::UNK);
    m_button_nucleic_acid_bimap =
        boost::assign::list_of<ButtonNucleicAcidBimapType::relation>
            (ui->na_a_btn, NucleicAcidTool::A)
            (ui->na_u_btn, NucleicAcidTool::U)
            (ui->na_g_btn, NucleicAcidTool::G)
            (ui->na_c_btn, NucleicAcidTool::C)
            (ui->na_t_btn, NucleicAcidTool::T)
            (ui->na_n_btn, NucleicAcidTool::N)
            (ui->na_r_btn, NucleicAcidTool::R)
            (ui->na_dr_btn, NucleicAcidTool::dR)
            (ui->na_p_btn, NucleicAcidTool::P)
            (ui->na_rna_btn, NucleicAcidTool::RNA_NUCLEOTIDE)
            (ui->na_dna_btn, NucleicAcidTool::DNA_NUCLEOTIDE)
            (ui->na_custom_nt_btn, NucleicAcidTool::CUSTOM_NUCLEOTIDE);
    // clang-format on

    connect(ui->amino_or_nucleic_group, &QButtonGroup::buttonClicked, this,
            &MonomerToolWidget::onAminoOrNucleicBtnClicked);
    connect(ui->amino_monomer_group, &QButtonGroup::buttonClicked, this,
            &MonomerToolWidget::onAminoAcidClicked);
    connect(ui->nucleic_monomer_group, &QButtonGroup::buttonClicked, this,
            &MonomerToolWidget::onNucleicAcidClicked);

    connect(ui->custom_monomer_btn, &CustomMonomerButton::customMonomerAccepted,
            this, &MonomerToolWidget::onCustomMonomerDialogAccepted);
    connect(ui->monomer_db_btn, &QToolButton::clicked, this,
            &MonomerToolWidget::onMonomerDbButtonClicked);
    connect(ui->monomer_db_last_used_btn, &QToolButton::clicked, this,
            &MonomerToolWidget::onMonomerDbLastUsedButtonClicked);

    m_rna_popup = new NucleotidePopup(NucleicAcidTool::RNA_NUCLEOTIDE,
                                      ModelKey::RNA_NUCLEOBASE, "R", "U", this);
    ui->na_rna_btn->setPopupWidget(m_rna_popup);

    m_dna_popup =
        new NucleotidePopup(NucleicAcidTool::DNA_NUCLEOTIDE,
                            ModelKey::DNA_NUCLEOBASE, "dR", "T", this);
    ui->na_dna_btn->setPopupWidget(m_dna_popup);

    m_custom_nt_popup = new CustomNucleotidePopup(this);
    ui->na_custom_nt_btn->setPopupWidget(m_custom_nt_popup);

    buildMonomerSymbolPopups();
    // Read the database directly rather than relying on any other database
    // listener (such as SketcherModel or the Monomer Database popup) having
    // run first
    m_database_connection =
        rdkit_extensions::MonomerDatabase::instance().subscribeToChanges(
            [this]() {
                QMetaObject::invokeMethod(
                    this, [this]() { updateMonomerSymbolPopups(); },
                    Qt::AutoConnection);
            });
    updateMonomerSymbolPopups();

    ui->monomeric_connection_group->setId(
        ui->covalent_or_disulfide_btn,
        static_cast<int>(MonomericConnectionTool::COVALENT_OR_DISULFIDE));
    ui->monomeric_connection_group->setId(
        ui->hbond_btn, static_cast<int>(MonomericConnectionTool::HBOND));
}

MonomerToolWidget::~MonomerToolWidget() = default;

void MonomerToolWidget::buildMonomerSymbolPopups()
{
    // The unknown monomer buttons have no popups, since their monomers are in
    // the Monomer Database popup's table
    ui->unk_btn->setToolTip(QString::fromStdString(
        AMINO_ACID_TOOL_TO_FULL_NAME.at(AminoAcidTool::UNK)));
    ui->na_n_btn->setToolTip("Unknown");

    // Each popup lists core monomers only, so its monomers are fixed. Loading a
    // custom database can change an analog's tooltip, though, if a custom
    // monomer has the same symbol as the core analog (causing it to override
    // the core monomer) but a different name. See updateMonomerSymbolPopups.
    const auto& db = rdkit_extensions::MonomerDatabase::instance();
    auto add_popup = [this](QAbstractButton* button, MonomerSymbolPopup* popup,
                            auto& popups) {
        auto* modular_btn = qobject_cast<ModularToolButton*>(button);
        Q_ASSERT_X(modular_btn, "MonomerToolWidget",
                   "Expected ModularToolButton");
        modular_btn->setPopupWidget(popup);
        modular_btn->setEnumItem(0);
        // updateCheckedButton() shows the indicator on the checked button
        modular_btn->showPopupIndicator(false);
        modular_btn->showPopupIndicatorOnHover(true);
        connect(popup, &MonomerSymbolPopup::monomerDatabaseRequested, this,
                &MonomerToolWidget::onMonomerDatabaseRequested);
        popups[button] = popup;
    };

    const auto analogs_by_aa =
        db.getCoreMonomersByNaturalAnalog(rdkit_extensions::ChainType::PEPTIDE);
    for (const auto& [button, aa_tool] : m_button_amino_acid_bimap.left) {
        if (aa_tool == AminoAcidTool::UNK) {
            continue;
        }
        const auto& symbol = AMINO_ACID_TOOL_TO_RES_NAME.at(aa_tool);
        add_popup(button,
                  new MonomerSymbolPopup(
                      MonomerToolType::AMINO_ACID, symbol,
                      get_analogs_for_button(
                          symbol, rdkit_extensions::ChainType::PEPTIDE,
                          analogs_by_aa),
                      this),
                  m_amino_acid_symbol_popups);
    }

    const auto analogs_by_na =
        db.getCoreMonomersByNaturalAnalog(rdkit_extensions::ChainType::RNA);
    for (const auto& [button, na_tool] : m_button_nucleic_acid_bimap.left) {
        auto res_it = NUCLEIC_ACID_TOOL_TO_RES_NAME.find(na_tool);
        if (na_tool == NucleicAcidTool::N ||
            res_it == NUCLEIC_ACID_TOOL_TO_RES_NAME.end()) {
            // the N button and the full-nucleotide buttons
            continue;
        }
        const auto& symbol = res_it->second;
        add_popup(
            button,
            new MonomerSymbolPopup(
                MonomerToolType::NUCLEIC_ACID, symbol,
                get_analogs_for_button(symbol, rdkit_extensions::ChainType::RNA,
                                       analogs_by_na),
                this),
            m_nucleic_acid_symbol_popups);
    }
}

void MonomerToolWidget::updateMonomerSymbolPopups()
{
    // The last-used database monomer may have a new name
    ui->monomer_db_last_used_btn->updateMonomerInfo();

    // Read the table's monomers and scan them once for all of the popups
    const auto& db = rdkit_extensions::MonomerDatabase::instance();
    const auto table_symbols =
        get_symbols_by_natural_analog(get_monomer_database_table_monomers(
            db.getCustomMonomers(), db.getCoreMonomers()));
    auto update_popups = [&table_symbols](auto& popups) {
        for (auto& [button, popup] : popups) {
            popup->updateFromDatabase(table_symbols);
            auto* modular_btn = static_cast<ModularToolButton*>(button);
            // A button whose popup would be empty behaves like a button
            // without a popup. This also hides the popup if it's open, and it
            // copies the popup's possibly updated tooltip to the button. The
            // tooltip is all that a database change can change: the button's
            // monomer, and so its text, icon and style sheet, never changes.
            modular_btn->setPopupEnabled(!popup->isEmpty());
        }
    };
    update_popups(m_amino_acid_symbol_popups);
    update_popups(m_nucleic_acid_symbol_popups);
}

void MonomerToolWidget::connectLocalSlots()
{
    AbstractDrawToolWidget::connectLocalSlots();

    connect(ui->monomeric_connection_group, &QButtonGroup::idClicked, this,
            &MonomerToolWidget::onConnectionButtonClicked);
}

void MonomerToolWidget::setModel(SketcherModel* model)
{
    AbstractDrawToolWidget::setModel(model);
    m_rna_popup->setModel(model);
    m_dna_popup->setModel(model);
    m_custom_nt_popup->setModel(model);
    for (auto& [button, popup] : m_amino_acid_symbol_popups) {
        popup->setModel(model);
    }
    for (auto& [button, popup] : m_nucleic_acid_symbol_popups) {
        popup->setModel(model);
    }
    updateCheckedButton();
}

void MonomerToolWidget::updateWidgetsEnabled()
{
    auto model = getModel();
    if (model == nullptr) {
        return;
    }
    auto has_peptide = model->hasPeptideSelection();
    auto has_na_base = model->hasNABaseSelection();
    auto has_na_sugar = model->hasNASugarSelection();
    auto has_na_phosphate = model->hasNAPhosphateSelection();
    bool has_any_na = has_na_base || has_na_sugar || has_na_phosphate;
    bool has_monomer_selection = has_peptide || has_any_na;

    // Apply selection active style to amino/nucleic pages
    ui->amino_page->setStyleSheet(has_peptide ? SELECTION_ACTIVE_STYLE : "");
    ui->nucleic_page->setStyleSheet(has_any_na ? SELECTION_ACTIVE_STYLE : "");

    // Enable amino acid buttons only if no monomer selection or peptides
    // are selected
    for (auto* btn : ui->amino_monomer_group->buttons()) {
        btn->setEnabled(!has_monomer_selection || has_peptide);
    }

    // Enable individual nucleic acid component buttons only if that
    // component type is in the selection (or there's no monomer selection)
    auto base_btns =
        std::to_array<QToolButton*>({ui->na_a_btn, ui->na_c_btn, ui->na_g_btn,
                                     ui->na_u_btn, ui->na_t_btn, ui->na_n_btn});
    for (auto* btn : base_btns) {
        btn->setEnabled(!has_monomer_selection || has_na_base);
    }
    ui->na_r_btn->setEnabled(!has_monomer_selection || has_na_sugar);
    ui->na_dr_btn->setEnabled(!has_monomer_selection || has_na_sugar);
    ui->na_p_btn->setEnabled(!has_monomer_selection || has_na_phosphate);

    // Full nucleotide buttons are never available for mutation
    ui->na_rna_btn->setEnabled(!has_monomer_selection);
    ui->na_dna_btn->setEnabled(!has_monomer_selection);
    ui->na_custom_nt_btn->setEnabled(!has_monomer_selection);
}

std::unordered_set<QAbstractButton*> MonomerToolWidget::getCheckableButtons()
{
    auto buttons = AbstractDrawToolWidget::getCheckableButtons();
    for (auto group : {ui->amino_monomer_group, ui->nucleic_monomer_group,
                       ui->monomeric_connection_group}) {
        for (auto button : group->buttons()) {
            buttons.insert(button);
        }
    }
    buttons.insert(ui->monomer_db_last_used_btn);
    return buttons;
}

void MonomerToolWidget::updateCheckedButton()
{
    auto model = getModel();
    if (model == nullptr) {
        return;
    }
    QAbstractButton* amino_button = nullptr;
    QAbstractButton* nucleic_button = nullptr;
    QAbstractButton* connection_button = nullptr;
    bool has_sel = model->hasActiveSelection();
    auto draw_tool = model->getDrawTool();
    // Synchronize the page with the model regardless of the draw tool, since
    // choosing a mutation target can switch the page while the Select or
    // Move/Rotate tool is active
    const bool amino_acid_page =
        model->getMonomerToolType() == MonomerToolType::AMINO_ACID;
    if (amino_acid_page) {
        ui->amino_monomer_btn->setChecked(true);
        ui->amino_or_nucleic_stack->setCurrentWidget(ui->amino_page);
    } else {
        ui->nucleic_monomer_btn->setChecked(true);
        ui->amino_or_nucleic_stack->setCurrentWidget(ui->nucleic_page);
    }
    // No monomer button is checked while there's a selection. While the
    // page's database monomer is active, the last-used button is checked
    // instead of a page button.
    auto& page_button = amino_acid_page ? amino_button : nucleic_button;
    const auto db_monomer = model->getMonomerDbMonomer();
    if (has_sel) {
        page_button = nullptr;
    } else if (draw_tool == DrawTool::MONOMER) {
        page_button =
            amino_acid_page
                ? m_button_amino_acid_bimap.right.at(model->getAminoAcidTool())
                : m_button_nucleic_acid_bimap.right.at(
                      model->getNucleicAcidTool());
    }
    if (draw_tool == DrawTool::MONOMERIC_CONNECTION) {
        auto connection_tool =
            model->getValueInt(ModelKey::MONOMERIC_CONNECTION_TOOL);
        connection_button =
            ui->monomeric_connection_group->button(connection_tool);
    }
    check_button_or_uncheck_group(amino_button, ui->amino_monomer_group);
    check_button_or_uncheck_group(nucleic_button, ui->nucleic_monomer_group);
    check_button_or_uncheck_group(connection_button,
                                  ui->monomeric_connection_group);
    ui->monomer_db_last_used_btn->setMonomer(db_monomer);
    ui->monomer_db_last_used_btn->setChecked(
        !has_sel && draw_tool == DrawTool::MONOMER_DB_MONOMER &&
        !db_monomer.symbol.empty());
    if (m_monomer_db_popup != nullptr) {
        m_monomer_db_popup->syncSelectionToModel();
    }
    const bool custom_monomer_selected = draw_tool == DrawTool::CUSTOM_MONOMER;
    ui->custom_monomer_btn->setChecked(custom_monomer_selected);
    ui->custom_monomer_btn->setChainType(
        ui->amino_or_nucleic_group->checkedButton() == ui->amino_monomer_btn
            ? rdkit_extensions::ChainType::PEPTIDE
            : rdkit_extensions::ChainType::RNA);

    // Only show the popup indicator arrow on the currently checked button
    for (auto& [btn, popup] : m_amino_acid_symbol_popups) {
        auto* modular_btn = qobject_cast<ModularToolButton*>(btn);
        Q_ASSERT_X(modular_btn, "MonomerToolWidget",
                   "Expected ModularToolButton");
        modular_btn->showPopupIndicator(btn == amino_button);
    }

    // sync amino acid analog popup state
    auto analog = model->getValueString(ModelKey::AMINO_ACID_SYMBOL);
    for (auto& [btn, popup] : m_amino_acid_symbol_popups) {
        auto* modular_btn = qobject_cast<ModularToolButton*>(btn);
        Q_ASSERT_X(modular_btn, "MonomerToolWidget",
                   "Expected ModularToolButton");
        // find the ID matching the current analog symbol
        for (auto& packet : popup->getButtonPackets()) {
            if (popup->getSymbolForId(packet.enum_int) == analog) {
                modular_btn->setEnumItem(packet.enum_int);
                break;
            }
        }
    }

    // Show the popup indicator only on the currently checked NA button
    for (auto& [btn, popup] : m_nucleic_acid_symbol_popups) {
        auto* modular_btn = qobject_cast<ModularToolButton*>(btn);
        modular_btn->showPopupIndicator(btn == nucleic_button);
    }

    // Sync only the active button's popup, and skip analog matches whose
    // symbol owns its own toolbar slot (e.g. dR appears in R's popup but
    // belongs on the dR button).
    auto na_analog = model->getValue(ModelKey::NUCLEIC_ACID_SYMBOL)
                         .value<NucleicAcidMutation>()
                         .symbol;
    auto active_it = m_nucleic_acid_symbol_popups.find(nucleic_button);
    if (active_it != m_nucleic_acid_symbol_popups.end()) {
        std::unordered_set<QString> other_standards;
        for (auto& [other_btn, other_popup] : m_nucleic_acid_symbol_popups) {
            if (other_btn != nucleic_button) {
                other_standards.insert(other_popup->getSymbolForId(0));
            }
        }
        auto* modular_btn = qobject_cast<ModularToolButton*>(nucleic_button);
        for (auto& packet : active_it->second->getButtonPackets()) {
            auto packet_symbol =
                active_it->second->getSymbolForId(packet.enum_int);
            if (packet_symbol != na_analog) {
                continue;
            }
            if (packet.enum_int != 0 &&
                other_standards.contains(packet_symbol)) {
                continue;
            }
            modular_btn->setEnumItem(packet.enum_int);
            break;
        }
    }

    ui->na_rna_btn->setEnumItem(static_cast<int>(model->getRNANucleobase()));
    ui->na_dna_btn->setEnumItem(static_cast<int>(model->getDNANucleobase()));

    // update the text displayed on the custom nucleotide button
    auto [sugar, base, phosphate] = model->getCustomNucleotide();
    const QString custom_nt_name_fmt("%1(%2)%3");
    auto custom_nt_name = custom_nt_name_fmt.arg(sugar, base, phosphate);
    ui->na_custom_nt_btn->setText(custom_nt_name);
    ui->na_custom_nt_btn->setToolTip(
        QString("Custom nucleotide: %1").arg(custom_nt_name));
}

void MonomerToolWidget::onAminoOrNucleicBtnClicked(QAbstractButton* button)
{
    QWidget* page = nullptr;
    MonomerToolType tool_type;
    if (button == ui->amino_monomer_btn) {
        page = ui->amino_page;
        tool_type = MonomerToolType::AMINO_ACID;
        ui->custom_monomer_btn->setChainType(
            rdkit_extensions::ChainType::PEPTIDE);
    } else {
        page = ui->nucleic_page;
        tool_type = MonomerToolType::NUCLEIC_ACID;
        ui->custom_monomer_btn->setChainType(rdkit_extensions::ChainType::RNA);
    }
    ui->amino_or_nucleic_stack->setCurrentWidget(page);
    auto* model = getModel();
    if (model->hasActiveSelection() ||
        !is_monomeric_draw_tool(model->getDrawTool())) {
        // Keep the current tool and only change the page. A shared tool
        // (select, move-rotate or erase) stays active, so switching pages and
        // straight back leaves it active. With a canvas selection, changing
        // pages must also not ping a remembered monomer into the selection.
        model->setValue(ModelKey::MONOMER_TOOL_TYPE, tool_type);
        return;
    }
    // Restore the monomeric tool that was last used on the new page
    const auto draw_tool = model->getDrawToolToRestore(tool_type);
    if (draw_tool == DrawTool::MONOMER_DB_MONOMER) {
        // The model is still on the previous page, so name the page that a
        // CHEM monomer belongs to
        activateMonomerDbMonomer(model->getMonomerDbMonomer(tool_type),
                                 tool_type);
        return;
    }
    model->setValues(
        {{ModelKey::DRAW_TOOL, QVariant::fromValue(draw_tool)},
         {ModelKey::MONOMER_TOOL_TYPE, QVariant::fromValue(tool_type)}});
    updateCheckedButton();
}

/**
 * When a tool button is clicked, update the model with the appropriate value
 * for the button
 */
template <typename T> static void
on_tool_clicked(SketcherModel* model, const ModelKey key,
                const boost::bimap<QAbstractButton*, T>& button_tool_bimap,
                QAbstractButton* button)
{
    auto tool = button_tool_bimap.left.at(button);
    ping_or_set_model_value(model, key, tool);
}

/**
 * If the model has a selection, ping the specified key/value.  Otherwise, set
 * the key to the value and ensure that the draw tool is set to MONOMER.
 */
template <typename T> static void
ping_or_set_model_value(SketcherModel* model, const ModelKey key, const T value)
{
    if (model->hasActiveSelection()) {
        // ping the model to indicate that we want to replace the selection
        // without changing the tool
        model->pingValue(key, value);
    } else {
        // change the tool
        model->setValues(
            {{ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::MONOMER)},
             {key, QVariant::fromValue(value)}});
    }
}

void MonomerToolWidget::onAminoAcidClicked(QAbstractButton* button)
{
    on_tool_clicked<AminoAcidTool>(getModel(), ModelKey::AMINO_ACID_TOOL,
                                   m_button_amino_acid_bimap, button);

    // Also set which specific analog is selected
    QString symbol;
    auto it = m_amino_acid_symbol_popups.find(button);
    if (it != m_amino_acid_symbol_popups.end()) {
        auto* modular_btn = qobject_cast<ModularToolButton*>(button);
        Q_ASSERT_X(modular_btn, "MonomerToolWidget",
                   "Expected ModularToolButton");
        symbol = it->second->getSymbolForId(modular_btn->getEnumItem());
    } else {
        auto tool = m_button_amino_acid_bimap.left.at(button);
        symbol = QString::fromStdString(AMINO_ACID_TOOL_TO_RES_NAME.at(tool));
    }
    ping_or_set_model_value(getModel(), ModelKey::AMINO_ACID_SYMBOL, symbol);
}

void MonomerToolWidget::onCustomMonomerDialogAccepted(
    const std::string& smiles, const rdkit_extensions::ChainType monomer_type)
{
    const auto database_monomer =
        rdkit_extensions::MonomerDatabase::instance().findMonomerBySmiles(
            smiles, monomer_type);
    if (database_monomer) {
        // The structure is already in the database, so use the database monomer
        // instead of a SMILES monomer. This either activates it (through the
        // side bar button if the user drew a standard monomer (e.g. alanine or
        // dA), or through the monomer database button otherwise) or, if there's
        // a selection, mutates the selected monomers.
        activateMonomerTool(*database_monomer);
        return;
    }

    auto model = getModel();
    const auto custom_monomer_value = QVariant::fromValue(
        std::make_pair(QString::fromStdString(smiles), monomer_type));
    if (model->hasActiveSelection()) {
        // setValue pings the model, which mutates the selection. The draw tool
        // is left unchanged.
        model->setValue(ModelKey::CUSTOM_MONOMER, custom_monomer_value);
        return;
    }

    // there's no selection, so we switch to the custom monomer tool with the
    // new monomer
    std::unordered_map<ModelKey, QVariant> values = {
        {ModelKey::TOOL_SET, QVariant::fromValue(ToolSet::MONOMERIC)},
        {ModelKey::DRAW_TOOL, QVariant::fromValue(DrawTool::CUSTOM_MONOMER)},
        {ModelKey::CUSTOM_MONOMER, custom_monomer_value}};
    if (monomer_type != rdkit_extensions::ChainType::CHEM) {
        // Switch to the matching polymer-type tab.
        const auto monomer_tool_type =
            monomer_type == rdkit_extensions::ChainType::PEPTIDE
                ? MonomerToolType::AMINO_ACID
                : MonomerToolType::NUCLEIC_ACID;
        values.insert({ModelKey::MONOMER_TOOL_TYPE,
                       QVariant::fromValue(monomer_tool_type)});
    }
    model->setValues(values);
}

void MonomerToolWidget::onNucleicAcidClicked(QAbstractButton* button)
{
    on_tool_clicked<NucleicAcidTool>(getModel(), ModelKey::NUCLEIC_ACID_TOOL,
                                     m_button_nucleic_acid_bimap, button);
    // if one of the full nucleotide buttons was clicked, we also need to inform
    // the model of the nucleotide type
    if (button == ui->na_rna_btn || button == ui->na_dna_btn) {
        auto* modular_button = static_cast<ModularToolButton*>(button);
        auto base = static_cast<StdNucleobase>(modular_button->getEnumItem());
        auto key = button == ui->na_rna_btn ? ModelKey::RNA_NUCLEOBASE
                                            : ModelKey::DNA_NUCLEOBASE;
        ping_or_set_model_value(getModel(), key, base);
    }

    // Set which specific analog is selected; falls back to the standard
    // base symbol when the button has no analog popup attached.
    auto na_tool = m_button_nucleic_acid_bimap.left.at(button);
    QString symbol;
    auto it = m_nucleic_acid_symbol_popups.find(button);
    if (it != m_nucleic_acid_symbol_popups.end()) {
        auto* modular_btn = qobject_cast<ModularToolButton*>(button);
        symbol = it->second->getSymbolForId(modular_btn->getEnumItem());
    } else {
        // Full-nucleotide tools (RNA/DNA/CUSTOM_NUCLEOTIDE) have no
        // single-residue mapping; skip the symbol ping for those.
        auto res_it = NUCLEIC_ACID_TOOL_TO_RES_NAME.find(na_tool);
        if (res_it == NUCLEIC_ACID_TOOL_TO_RES_NAME.end()) {
            return;
        }
        symbol = QString::fromStdString(res_it->second);
    }
    ping_or_set_model_value(getModel(), ModelKey::NUCLEIC_ACID_SYMBOL,
                            NucleicAcidMutation{na_tool, symbol});
}

void MonomerToolWidget::onMonomerDbButtonClicked()
{
    auto* model = getModel();
    if (model == nullptr) {
        return;
    }
    auto* popup = getMonomerDatabasePopup();
    if (popup->isVisible()) {
        popup->hide();
        return;
    }
    popup->showPopup();
}

void MonomerToolWidget::onMonomerDbLastUsedButtonClicked()
{
    auto* model = getModel();
    if (model == nullptr) {
        return;
    }
    // The page's last-used database monomer belongs on the current page.
    // Nothing happens if there isn't one.
    activateMonomerDbMonomer(model->getMonomerDbMonomer());
}

void MonomerToolWidget::onMonomerDatabaseRequested(
    const MonomerDatabaseFilter& filter)
{
    if (getModel() == nullptr) {
        return;
    }
    getMonomerDatabasePopup()->showPopupWithFilter(filter);
}

MonomerDatabasePopup* MonomerToolWidget::getMonomerDatabasePopup()
{
    if (m_monomer_db_popup == nullptr) {
        m_monomer_db_popup =
            new MonomerDatabasePopup(getModel(), ui->monomer_db_btn, this);
        m_monomer_db_popup->setLoadDatabaseVisible(
            m_load_monomer_database_visible);
        configure_button_popup(ui->monomer_db_btn, m_monomer_db_popup);
        connect(m_monomer_db_popup, &MonomerDatabasePopup::monomerChosen, this,
                &MonomerToolWidget::activateMonomerTool);
    }
    return m_monomer_db_popup;
}

void MonomerToolWidget::setLoadMonomerDatabaseVisible(bool visible)
{
    m_load_monomer_database_visible = visible;
    if (m_monomer_db_popup != nullptr) {
        m_monomer_db_popup->setLoadDatabaseVisible(visible);
    }
}

void MonomerToolWidget::activateMonomerDbMonomer(
    const rdkit_extensions::MonomerID& monomer,
    std::optional<MonomerToolType> chem_page)
{
    auto* model = getModel();
    if (model == nullptr || monomer.symbol.empty()) {
        return;
    }
    // CHEM monomers belong on either page, so they use chem_page, or the
    // current page if that isn't given
    auto page = chem_page.value_or(model->getMonomerToolType());
    if (monomer.chain_type == rdkit_extensions::ChainType::PEPTIDE) {
        page = MonomerToolType::AMINO_ACID;
    } else if (monomer.chain_type == rdkit_extensions::ChainType::RNA) {
        page = MonomerToolType::NUCLEIC_ACID;
    }
    // Pinging the page's database monomer key mutates any selected monomers of
    // a matching type. The page's AMINO_ACID_TOOL or NUCLEIC_ACID_TOOL is left
    // alone, so it still names the page's last standard monomer button.
    activateMonomer(
        page, DrawTool::MONOMER_DB_MONOMER,
        {{get_monomer_db_monomer_key(page), QVariant::fromValue(monomer)}});
}

/**
 * Find the standard monomer button whose long-press popup lists the given
 * monomer. The buttons are searched in tool order, which keeps the choice
 * deterministic, and a button whose own standard monomer it is wins over a
 * button that lists it as an analog (e.g. dR is in the R button's popup, but
 * it belongs to the dR button).
 * @return the button's tool, or nullopt if no popup lists the monomer
 */
template <typename T> static std::optional<T> find_tool_for_popup_monomer(
    const boost::bimap<QAbstractButton*, T>& button_tool_bimap,
    const std::unordered_map<QAbstractButton*, MonomerSymbolPopup*>& popups,
    const rdkit_extensions::MonomerID& monomer)
{
    std::optional<T> analog_tool;
    // Note that the right view is sorted by tool
    for (const auto& tool_and_button : button_tool_bimap.right) {
        auto popup_it = popups.find(tool_and_button.second);
        if (popup_it == popups.end()) {
            continue;
        }
        auto id = popup_it->second->getIdForMonomer(monomer);
        if (id == 0) {
            return tool_and_button.first;
        } else if (id.has_value() && !analog_tool.has_value()) {
            analog_tool = tool_and_button.first;
        }
    }
    return analog_tool;
}

bool MonomerToolWidget::activatePopupMonomer(
    const rdkit_extensions::MonomerID& monomer)
{
    if (getModel() == nullptr) {
        return false;
    }
    const auto symbol = QString::fromStdString(monomer.symbol);
    if (monomer.chain_type == rdkit_extensions::ChainType::PEPTIDE) {
        auto tool = find_tool_for_popup_monomer(
            m_button_amino_acid_bimap, m_amino_acid_symbol_popups, monomer);
        if (!tool.has_value()) {
            return false;
        }
        // Pinging AMINO_ACID_SYMBOL mutates any selected amino acids
        activateMonomer(
            MonomerToolType::AMINO_ACID, DrawTool::MONOMER,
            {{ModelKey::AMINO_ACID_TOOL, QVariant::fromValue(*tool)},
             {ModelKey::AMINO_ACID_SYMBOL, QVariant::fromValue(symbol)}});
        return true;
    }
    if (monomer.chain_type == rdkit_extensions::ChainType::RNA) {
        auto tool = find_tool_for_popup_monomer(
            m_button_nucleic_acid_bimap, m_nucleic_acid_symbol_popups, monomer);
        if (!tool.has_value()) {
            return false;
        }
        // Pinging NUCLEIC_ACID_SYMBOL mutates any selected nucleic acid
        // monomers of the tool's monomer type
        activateMonomer(
            MonomerToolType::NUCLEIC_ACID, DrawTool::MONOMER,
            {{ModelKey::NUCLEIC_ACID_TOOL, QVariant::fromValue(*tool)},
             {ModelKey::NUCLEIC_ACID_SYMBOL,
              QVariant::fromValue(NucleicAcidMutation{*tool, symbol})}});
        return true;
    }
    return false;
}

void MonomerToolWidget::activateMonomerTool(
    const rdkit_extensions::MonomerID& monomer)
{
    if (!activatePopupMonomer(monomer)) {
        activateMonomerDbMonomer(monomer);
    }
}

void MonomerToolWidget::activateMonomer(
    MonomerToolType page, DrawTool draw_tool,
    std::unordered_map<ModelKey, QVariant> values)
{
    auto* model = getModel();
    // Note that setValues() pings every key, so each key here must be checked
    // against SketcherWidget::applyModelValuePingToTargets
    values.emplace(ModelKey::MONOMER_TOOL_TYPE, QVariant::fromValue(page));
    if (!model->hasActiveSelection()) {
        // Activate the monomer. SketcherModel records the draw tool as the
        // page's last monomeric tool. (A mutation deliberately leaves the draw
        // tool unchanged.)
        values.emplace(ModelKey::DRAW_TOOL, QVariant::fromValue(draw_tool));
    }
    model->setValues(values);
}

void MonomerToolWidget::onConnectionButtonClicked(int button_id)
{
    auto model = getModel();
    auto tool = MonomericConnectionTool(button_id);
    if (!model->hasActiveSelection()) {
        // update the model
        std::unordered_map<ModelKey, QVariant> kv_pairs = {
            {ModelKey::DRAW_TOOL,
             QVariant::fromValue(DrawTool::MONOMERIC_CONNECTION)},
            {ModelKey::MONOMERIC_CONNECTION_TOOL, QVariant::fromValue(tool)},
        };
        model->setValues(kv_pairs);
    }
}

} // namespace sketcher
} // namespace schrodinger
