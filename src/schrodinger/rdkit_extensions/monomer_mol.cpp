#include "schrodinger/rdkit_extensions/monomer_mol.h"

#include <rdkit/GraphMol/QueryAtom.h>
#include <rdkit/GraphMol/ROMol.h>
#include <rdkit/GraphMol/RWMol.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/SmilesParse/SmilesWrite.h>
#include <rdkit/GraphMol/SubstanceGroup.h>
#include <rdkit/GraphMol/MonomerInfo.h>

#include <algorithm>
#include <cctype>
#include <iostream>
#include <ranges>
#include <unordered_map>
#include <unordered_set>
#include <boost/functional/hash.hpp>
#include <fmt/format.h>
#include <optional>

#include "schrodinger/rdkit_extensions/capture_rdkit_log.h"
#include "schrodinger/rdkit_extensions/helm.h"
#include "schrodinger/rdkit_extensions/helm/helm_parser.h" // for is_smiles_monomer
#include "schrodinger/rdkit_extensions/monomer_database.h"

namespace schrodinger::rdkit_extensions
{

NucleicAcidMonomerType get_na_monomer_type(std::string_view residue_name,
                                           ChainType chain_type)
{
    const auto named_type =
        [](std::string_view name) -> std::optional<NucleicAcidMonomerType> {
        if (name.empty()) {
            return std::nullopt;
        }
        if (name == "A" || name == "C" || name == "G" || name == "T" ||
            name == "U" || name == "N") {
            return NucleicAcidMonomerType::BASE;
        }
        const auto suffix =
            std::tolower(static_cast<unsigned char>(name.back()));
        if (suffix == 'p') {
            return NucleicAcidMonomerType::PHOSPHATE;
        }
        if (suffix == 'r') {
            return NucleicAcidMonomerType::SUGAR;
        }
        return std::nullopt;
    };
    const auto analog = MonomerDatabase::instance().getNaturalAnalog(
        std::string(residue_name), chain_type);
    if (analog) {
        if (const auto type = named_type(*analog)) {
            return *type;
        }
    }
    if (const auto type = named_type(residue_name)) {
        return *type;
    }
    return NucleicAcidMonomerType::BASE;
}

namespace
{

// R-group numbers found in a monomer SMILES (for example, R1 becomes 1).
using AttachmentPoints = std::unordered_set<unsigned int>;
// Parsed R-group numbers keyed by SMILES; nullopt means the SMILES did not
// parse.
using AttachmentPointCache =
    std::unordered_map<std::string, std::optional<AttachmentPoints>>;

std::pair<unsigned int, unsigned int> getAttchpts(const std::string& linkage)
{
    // in form RX-RY, returns {X, Y}
    auto dash = linkage.find('-');
    if (dash == std::string::npos) {
        throw std::runtime_error(
            fmt::format("Invalid linkage format: {}", linkage));
    }
    return {std::stoi(linkage.substr(1, dash - 1)),
            std::stoi(linkage.substr(dash + 2))};
}

// helper api to the specific R-group used by a monomer to form a bond
std::optional<std::string> getAttachmentPoint(const RDKit::Bond* bond,
                                              const RDKit::Atom* monomer)
{
    std::string linkage;
    if (!bond->getPropIfPresent(LINKAGE, linkage) || linkage.empty()) {
        return std::optional<std::string>{};
    }

    // hydrogen pairings are currently unsupported
    if (linkage.starts_with("pair")) {
        return std::optional<std::string>{};
    }

    // Assume linkage is valid
    auto attachment_point = (bond->getBeginAtom() == monomer
                                 ? linkage.substr(0, linkage.find('-'))
                                 : linkage.substr(linkage.find('-') + 1));

    return std::make_optional<std::string>(std::move(attachment_point));
}

// helper api to get how may times an R-group is used by a monomer
unsigned int getAttachmentPointUseCount(const RDKit::Atom* monomer,
                                        const std::string& attachment_point)
{
    auto& mol = monomer->getOwningMol();
    auto count = 0u;
    for (auto bond : mol.atomBonds(monomer)) {
        if (auto used_attach_pt = getAttachmentPoint(bond, monomer);
            used_attach_pt && used_attach_pt == attachment_point) {
            ++count;
        }
    }

    return count;
}

std::optional<AttachmentPoints>
parseMonomerAttachmentPoints(const std::string& monomer_smiles)
{
    using namespace RDKit::v2::SmilesParse;

    // Parse the SMILES literally
    static const SmilesParserParams smi_opts{
        .sanitize = false, .removeHs = false, .replacements = {}};

    [[maybe_unused]] CaptureRDErrorLog rdkit_log;
    auto atomistic_mol = MolFromSmiles(monomer_smiles, smi_opts);

    // it's unlikely we'll have invalid inline or database SMILES
    if (!atomistic_mol) {
        [[unlikely]] return std::nullopt;
    }

    AttachmentPoints points;
    unsigned int map_num;
    std::string rgroup_label;
    for (auto atom : atomistic_mol->atoms()) {
        if (atom->getPropIfPresent(RDKit::common_properties::molAtomMapNumber,
                                   map_num)) {
            points.insert(map_num);
        }

        if (atom->getPropIfPresent(RDKit::common_properties::atomLabel,
                                   rgroup_label) &&
            rgroup_label.starts_with("_R")) {
            points.insert(std::stol(rgroup_label.substr(2)));
        }
    }

    return points;
}

bool monomerSmilesHasAttachmentPoint(const std::string& monomer_smiles,
                                     const std::string& attachment_point,
                                     AttachmentPointCache& cache)
{
    auto it = cache.find(monomer_smiles);
    if (it == cache.end()) {
        auto points = parseMonomerAttachmentPoints(monomer_smiles);
        it = cache.emplace(monomer_smiles, std::move(points)).first;
    }

    if (!it->second) {
        return false;
    }

    // assume this is a valid rgroup
    const unsigned int rgroup_num = std::stol(attachment_point.substr(1));
    return it->second->contains(rgroup_num);
}

std::string canonicalize_smiles(const std::string& smiles)
{
    using namespace RDKit::v2::SmilesParse;
    static const SmilesParserParams smi_opts{
        .sanitize = false, .removeHs = false, .replacements = {}};

    try {
        [[maybe_unused]] CaptureRDErrorLog rdkit_log;
        auto mol = MolFromSmiles(smiles, smi_opts);
        if (mol) {
            return RDKit::MolToSmiles(*mol);
        }
        std::cerr << fmt::format(
            "Warning: Unable to canonicalize SMILES '{}'. Using original "
            "SMILES.\n",
            smiles);
    } catch (...) {
        // If canonicalization fails by exception, keep original string
        std::cerr << fmt::format(
            "Warning: Exception while canonicalizing SMILES '{}'. Using "
            "original SMILES.\n",
            smiles);
    }
    return smiles;
}

void validateAttachmentPointWithDB(
    const RDKit::Atom* monomer, const std::string& attachment_point,
    fmt::memory_buffer& errors,
    const schrodinger::rdkit_extensions::MonomerDatabase& monomer_db,
    AttachmentPointCache& cache)
{
    std::string atom_label;
    if (!monomer->getPropIfPresent(ATOM_LABEL, atom_label)) {
        fmt::format_to(
            std::back_inserter(errors),
            "'{}' attachment point in residue='{}' within polymer='{}' is not "
            "supported due to an invalid monomer id.\n",
            attachment_point, get_residue_number(monomer),
            get_polymer_id(monomer));
        return;
    }

    // Validate individual monomers. The below procedure tries to account for
    // monomer lists
    auto chain_type = getChainType(*monomer);
    size_t start = 0;
    auto separator = monomer->hasProp(MONOMER_LIST)
                         ? atom_label[atom_label.find_first_of(",+")]
                         : '\n';
    while (start < atom_label.size()) {
        size_t end = atom_label.find(separator, start);
        if (end == std::string_view::npos) {
            end = atom_label.size();
        }

        auto item = atom_label.substr(start, end - start);
        start = end + 1; // advance location of separator

        std::string monomer_id{item.substr(0, item.find(':'))};

        // strip surrounding brackets
        if (monomer_id.front() == '[' && monomer_id.back() == ']') {
            monomer_id = monomer_id.substr(1, monomer_id.size() - 2);
        }

        auto smiles = monomer_db.getMonomerSmiles(monomer_id, chain_type);
        if (!smiles) {
            fmt::format_to(
                std::back_inserter(errors),
                "Monomer id = '{}' was not found in the monomer database\n",
                monomer_id);
            continue;
        }

        const bool has_attachment_point =
            monomerSmilesHasAttachmentPoint(*smiles, attachment_point, cache);
        if (!has_attachment_point) {
            fmt::format_to(
                std::back_inserter(errors),
                "'{}' attachment point does not exist for monomer='{}' "
                "residue='{}' within polymer='{}' in the monomer database \n",
                attachment_point, monomer_id, get_residue_number(monomer),
                get_polymer_id(monomer));
        }
    }
}

void validateAtomAttachmentPoints(
    const RDKit::Atom* monomer, fmt::memory_buffer& errors,
    const schrodinger::rdkit_extensions::MonomerDatabase* monomer_db,
    AttachmentPointCache& cache)
{
    auto& mol = monomer->getOwningMol();
    bool smiles_flag = false;
    const bool is_smiles =
        monomer->getPropIfPresent(SMILES_MONOMER, smiles_flag) && smiles_flag;
    for (auto bond : mol.atomBonds(monomer)) {
        if (auto attach_pt = getAttachmentPoint(bond, monomer); attach_pt) {
            if (getAttachmentPointUseCount(monomer, *attach_pt) > 1) {
                fmt::format_to(std::back_inserter(errors),
                               "'{}' attachment point in residue='{}' within "
                               "polymer='{}' has been used multiple times\n",
                               *attach_pt, get_residue_number(monomer),
                               get_polymer_id(monomer));
            }

            if (is_smiles) {
                std::string atom_label;
                if (!monomer->getPropIfPresent(ATOM_LABEL, atom_label)) {
                    fmt::format_to(
                        std::back_inserter(errors),
                        "'{}' attachment point in residue='{}' within "
                        "polymer='{}' is not supported due to an invalid "
                        "monomer id.\n",
                        *attach_pt, get_residue_number(monomer),
                        get_polymer_id(monomer));
                } else {
                    const bool has_attachment_point =
                        monomerSmilesHasAttachmentPoint(atom_label, *attach_pt,
                                                        cache);
                    if (!has_attachment_point) {
                        fmt::format_to(
                            std::back_inserter(errors),
                            "'{}' attachment point in residue='{}' within "
                            "polymer='{}' does not exist in the inline "
                            "SMILES\n",
                            *attach_pt, get_residue_number(monomer),
                            get_polymer_id(monomer));
                    }
                }
            } else if (monomer_db) {
                validateAttachmentPointWithDB(monomer, *attach_pt, errors,
                                              *monomer_db, cache);
            }
        }
    }
}

} // unnamed namespace

ChainType getChainType(std::string_view polymer_id)
{
    if (polymer_id.find("PEPTIDE") == 0) {
        return ChainType::PEPTIDE;
    } else if (polymer_id.find("RNA") == 0) {
        // HELM labels both DNA and RNA as RNA
        return ChainType::RNA;
    } else if (polymer_id.find("CHEM") == 0) {
        return ChainType::CHEM;
    } else {
        throw std::out_of_range(fmt::format(
            "Invalid polymer id: {}. Must be one of PEPTIDE, RNA, CHEM",
            polymer_id));
    }
}

ChainType getChainType(const RDKit::Atom& monomer)
{
    return getChainType(get_polymer_id(&monomer));
}

ChainType toChainType(std::string_view chain_type)
{
    if (chain_type == "PEPTIDE") {
        return ChainType::PEPTIDE;
    } else if (chain_type == "RNA") {
        return ChainType::RNA;
    } else if (chain_type == "DNA") {
        return ChainType::DNA;
    } else if (chain_type == "CHEM") {
        return ChainType::CHEM;
    } else {
        throw std::invalid_argument("Invalid chain type");
    }
}

std::string toString(ChainType chain_type)
{
    switch (chain_type) {
        case ChainType::PEPTIDE:
            return "PEPTIDE";
        case ChainType::RNA:
            return "RNA";
        case ChainType::DNA:
            return "DNA";
        case ChainType::CHEM:
            return "CHEM";
        default:
            throw std::invalid_argument("Invalid chain type");
    }
}

/**
 * Ensure that we can add a new connection to the given bond, and throw an
 * exception if we can't.
 */
static void sanityCheckBeforeAddingConnectionToExistingBond(
    const RDKit::Bond* const bond, size_t monomer1, size_t monomer2,
    const std::string& linkage, const bool is_custom_bond)
{
    std::string old_linkage;

    // If the linkage property isn't set, something went wrong
    if (!bond->getPropIfPresent(LINKAGE, old_linkage)) {
        throw std::runtime_error(fmt::format(
            "No linkage property on bond between atom={} and atom={}", monomer1,
            monomer2));
    }

    // We allow adding a "duplicate" backbone connection, but only if it
    // goes in reverse, which means we are dealing with a cyclic dipeptide.
    if (old_linkage.find(linkage) != std::string::npos &&
        bond->getBeginAtomIdx() == monomer1) {
        throw std::runtime_error(
            fmt::format("Can't duplicate {} bond between atom={} and atom={}",
                        linkage, monomer1, monomer2));
    }

    // Since hydrogen bonding and covalent bonds are different types of bond
    // serializing them with the same bond type doesn't make too much sense.
    if (linkage.find("pair") == 0 ||
        old_linkage.find("pair") != std::string::npos) {
        throw std::runtime_error(
            fmt::format("Multiple bonds can't include hydrogen bond for "
                        "bond between atom={} and atom={}",
                        monomer1, monomer2));
    }

    if (is_custom_bond) {
        // FIXME: For now, don't allow multiple custom bonds between the
        // same two atoms
        if (bond->hasProp(CUSTOM_BOND)) {
            throw std::runtime_error(
                fmt::format("Multiple custom bonds not supported for "
                            "bond between atom={} and atom={}",
                            monomer1, monomer2));
        }
    } else {
        if (!bond->hasProp(CUSTOM_BOND) ||
            bond->getProp<std::string>(CUSTOM_BOND) != old_linkage) {
            throw std::runtime_error(
                fmt::format("More than two connections not supported for "
                            "bond between atom={} and atom={}",
                            monomer1, monomer2));
        }
    }
}

// E.g., turn "R3-R1" into "R1-R3"
std::string reverse_linkage(const std::string& linkage)
{
    auto [begin_attchpt, end_attchpt] = getAttchpts(linkage);
    return fmt::format("R{}-R{}", end_attchpt, begin_attchpt);
}

std::pair<RDKit::Bond*, ConnectionAdded>
addConnection(RDKit::RWMol& monomer_mol, size_t monomer1, size_t monomer2,
              const std::string& linkage, const bool is_custom_bond)
{
    auto bond_creation = ConnectionAdded::NEW_BOND_ADDED;
    RDKit::Bond* bond = monomer_mol.getBondBetweenAtoms(monomer1, monomer2);
    // if bond already exists, extend linkage information
    if (bond) {
        sanityCheckBeforeAddingConnectionToExistingBond(
            bond, monomer1, monomer2, linkage, is_custom_bond);
        if (is_custom_bond) {
            if (bond->getBeginAtomIdx() == monomer2) {
                // The bond already exists, but its direction is backwards, so
                // we need to reverse the linkage string.
                bond->setProp(CUSTOM_BOND, reverse_linkage(linkage));
            } else {
                bond->setProp(CUSTOM_BOND, linkage);
            }
            bond_creation =
                ConnectionAdded::CUSTOM_CONNECTION_ADDED_TO_EXISTING_BOND;
        } else {
            bond->setProp(LINKAGE, linkage);
            bond_creation =
                ConnectionAdded::STANDARD_CONNECTION_ADDED_TO_EXISTING_BOND;
        }
    } else {
        auto create_bond = [&](unsigned int first_monomer,
                               unsigned int second_monomer,
                               ::RDKit::Bond::BondType bond_type,
                               const std::string& linkage_prop) {
            const auto new_total =
                monomer_mol.addBond(first_monomer, second_monomer, bond_type);
            auto bond = monomer_mol.getBondWithIdx(new_total - 1);
            bond->setProp(LINKAGE, linkage_prop);
            if (is_custom_bond) {
                bond->setProp(CUSTOM_BOND, linkage_prop);
            }
            return bond;
        };

        // Connections that use specific and different attachment points (such
        // as R2-R1 or R3-R1) should be set as directional (dative) bonds so
        // that substructure matching and canonicalization can take sequence
        // direction into account. To ensure consistent bond directionality, we
        // always set the direction from the higher attachment point to the
        // lower attachment point.
        bool set_directional_bond = false;
        if (linkage.front() != 'p' && linkage.find('?') == std::string::npos) {
            auto [begin_attchpt, end_attchpt] = getAttchpts(linkage);
            if (begin_attchpt > end_attchpt) {
                bond = create_bond(monomer1, monomer2, ::RDKit::Bond::DATIVE,
                                   linkage);
                set_directional_bond = true;
            } else if (begin_attchpt < end_attchpt) {
                bond = create_bond(monomer2, monomer1, ::RDKit::Bond::DATIVE,
                                   reverse_linkage(linkage));
                set_directional_bond = true;
            }
        }

        if (!set_directional_bond) {
            auto bond_type = (linkage.front() == 'p' ? ::RDKit::Bond::ZERO
                                                     : ::RDKit::Bond::SINGLE);
            bond = create_bond(monomer1, monomer2, bond_type, linkage);
        }
    }

    if (!is_custom_bond && linkage == BRANCH_LINKAGE) {
        // monomer2 is a branch monomer
        monomer_mol.getAtomWithIdx(monomer2)->setProp(BRANCH_MONOMER, true);
    }
    return {bond, bond_creation};
}

std::pair<RDKit::Bond*, ConnectionAdded>
addConnection(RDKit::RWMol& monomer_mol, size_t monomer1, size_t monomer2,
              ConnectionType connection_type)
{
    switch (connection_type) {
        case ConnectionType::FORWARD:
            return addConnection(monomer_mol, monomer1, monomer2,
                                 BACKBONE_LINKAGE);
        case ConnectionType::SIDECHAIN:
            return addConnection(monomer_mol, monomer1, monomer2,
                                 BRANCH_LINKAGE);
    }
    throw std::runtime_error("Invalid connection type");
}

std::unique_ptr<Monomer> makeMonomer(const std::string_view name,
                                     const std::string_view chain_id,
                                     const int residue_number,
                                     const bool is_smiles)
{
    auto a = std::make_unique<::RDKit::Atom>();
    std::string n{name};
    a->setProp(ATOM_LABEL, n);
    a->setProp("Name", n);
    a->setProp("smilesSymbol", n);
    // Always start with BRANCH_MONOMER as false, will be set to
    // true if branch linkage is made to this monomer
    a->setProp(BRANCH_MONOMER, false);
    a->setProp(SMILES_MONOMER, is_smiles);

    // hack to get some level of canonicalization for monomer mols
    static boost::hash<std::string> hasher;
    // Canonicalize SMILES monomers before hashing and store canonicalized
    std::string canon_smiles = is_smiles ? canonicalize_smiles(n) : n;
    a->setProp(CANONICAL_SMILES, canon_smiles);
    a->setIsotope(hasher(canon_smiles));
    a->setNoImplicit(true);

    auto* residue_info = new ::RDKit::AtomPDBResidueInfo();
    residue_info->setResidueNumber(residue_number);
    residue_info->setResidueName(n);
    residue_info->setChainId(std::string{chain_id});
    a->setMonomerInfo(residue_info);
    return a;
}

void mutateMonomer(RDKit::ROMol& monomer_mol, const unsigned int monomer_idx,
                   const std::string_view helm_symbol,
                   const std::optional<bool> is_smiles)
{
    auto* atom = monomer_mol.getAtomWithIdx(monomer_idx);
    if (atom == nullptr) {
        throw std::runtime_error(fmt::format("Atom {} not found", monomer_idx));
    }
    if (is_dummy_atom(atom)) {
        throw std::runtime_error(
            fmt::format("Cannot mutate dummy atom {}", monomer_idx));
    }
    std::string helm_symbol_str{helm_symbol};
    atom->setProp(ATOM_LABEL, helm_symbol_str);
    atom->setProp("Name", helm_symbol_str);
    atom->setProp("smilesSymbol", helm_symbol_str);
    atom->clearProp(MONOMER_LIST);

    // Note: If the atom was a branch monomer before, it remains one after
    // mutation.
    // Check the monomer DB to determine if this is a known monomer or SMILES.
    // Known monomers (e.g. "A", "dR") should not be marked as SMILES.
    auto chain_type = getChainType(*atom);
    auto& db = MonomerDatabase::instance();
    bool in_db = db.getMonomerSmiles(helm_symbol_str, chain_type).has_value();
    bool is_smiles_bool =
        is_smiles.value_or(!in_db && helm::is_smiles_monomer(helm_symbol_str));
    atom->setProp(SMILES_MONOMER, is_smiles_bool);

    // hack to get some level of canonicalization for monomer mols
    static boost::hash<std::string> hasher;
    // Canonicalize SMILES monomers before storing and hashing
    std::string canon_smiles =
        is_smiles_bool ? canonicalize_smiles(helm_symbol_str) : helm_symbol_str;
    atom->setProp(CANONICAL_SMILES, canon_smiles);
    atom->setIsotope(hasher(canon_smiles));

    auto res_info =
        dynamic_cast<RDKit::AtomPDBResidueInfo*>(atom->getMonomerInfo());
    if (res_info == nullptr) {
        throw std::runtime_error(
            fmt::format("Atom {} does not have residue info", atom->getIdx()));
    }
    res_info->setResidueName(helm_symbol_str);
}

void replaceSmilesMonomersWithDatabaseMonomers(RDKit::ROMol& monomer_mol)
{
    const auto& db = MonomerDatabase::instance();
    for (auto* atom : monomer_mol.atoms()) {
        bool is_smiles = false;
        if (!atom->getPropIfPresent(SMILES_MONOMER, is_smiles) || !is_smiles) {
            continue;
        }
        ChainType chain_type;
        try {
            chain_type = getChainType(*atom);
        } catch (const std::out_of_range&) {
            // Unknown polymer types such as BLOB do not have a monomer DB
            // namespace, so keep their inline structures unchanged.
            continue;
        }
        const auto smiles = atom->getProp<std::string>(ATOM_LABEL);
        if (const auto db_monomer =
                db.findMonomerBySmiles(smiles, chain_type)) {
            mutateMonomer(monomer_mol, atom->getIdx(), db_monomer->symbol,
                          /*is_smiles=*/false);
        }
    }
}

size_t addMonomer(RDKit::RWMol& monomer_mol, std::string_view name,
                  int residue_number, std::string_view chain_id,
                  MonomerType monomer_type)
{
    auto monomer = makeMonomer(name, chain_id, residue_number,
                               monomer_type == MonomerType::SMILES);
    bool update_label = true;
    bool take_ownership = true;
    auto new_index =
        monomer_mol.addAtom(monomer.release(), update_label, take_ownership);
    return new_index;
}

size_t addMonomer(RDKit::RWMol& monomer_mol, std::string_view name,
                  MonomerType monomer_type)
{
    if (monomer_mol.getNumAtoms() == 0) {
        throw std::invalid_argument(
            "No atoms in molecule to determine chain ID");
    }
    const auto* last_monomer =
        monomer_mol.getAtomWithIdx(monomer_mol.getNumAtoms() - 1);
    const auto chain_id = get_polymer_id(last_monomer);
    const auto residue_number = get_residue_number(last_monomer) + 1;
    return addMonomer(monomer_mol, name, residue_number, chain_id,
                      monomer_type);
}

void setResidueNumber(RDKit::Atom* atom, int residue_number)
{
    auto* residue_info =
        static_cast<RDKit::AtomPDBResidueInfo*>(atom->getMonomerInfo());
    if (residue_info == nullptr) {
        throw std::runtime_error(
            fmt::format("Atom {} does not have residue info", atom->getIdx()));
    }
    residue_info->setResidueNumber(residue_number);
}

static void setPolymerId(RDKit::Atom* atom, std::string_view polymer_id)
{
    auto* residue_info =
        static_cast<RDKit::AtomPDBResidueInfo*>(atom->getMonomerInfo());
    if (residue_info == nullptr) {
        throw std::runtime_error(
            fmt::format("Atom {} does not have residue info", atom->getIdx()));
    }
    residue_info->setChainId(std::string{polymer_id});
}

static bool bondBelongsToPolymer(const RDKit::Bond* bond,
                                 std::string_view polymer_id)
{
    auto begin_atom = bond->getBeginAtom();
    auto end_atom = bond->getEndAtom();
    return !is_dummy_atom(begin_atom) && !is_dummy_atom(end_atom) &&
           get_polymer_id(begin_atom) == polymer_id &&
           get_polymer_id(end_atom) == polymer_id;
}

static bool isResidueOrderingLinkage(const RDKit::Bond* bond)
{
    auto linkage = bond->getProp<std::string>(LINKAGE);
    return linkage == BACKBONE_LINKAGE || linkage == BRANCH_LINKAGE;
}

static std::string getPolymerIdPrefix(const RDKit::Atom* atom)
{
    auto polymer_id = get_polymer_id(atom);
    auto suffix_pos = polymer_id.find_first_of("0123456789");
    return polymer_id.substr(0, suffix_pos);
}

static bool isCustomOnlyConnection(const RDKit::Bond* bond)
{
    std::string custom_bond;
    return bond->getPropIfPresent<std::string>(CUSTOM_BOND, custom_bond) &&
           custom_bond == bond->getProp<std::string>(LINKAGE);
}

static bool bondDefinesPolymerComponent(const RDKit::Bond* bond)
{
    auto begin_atom = bond->getBeginAtom();
    auto end_atom = bond->getEndAtom();
    if (is_dummy_atom(begin_atom) || is_dummy_atom(end_atom) ||
        getPolymerIdPrefix(begin_atom) != getPolymerIdPrefix(end_atom) ||
        isCustomOnlyConnection(bond)) {
        return false;
    }

    auto linkage = bond->getProp<std::string>(LINKAGE);
    if (linkage == BACKBONE_LINKAGE) {
        return true;
    } else if (linkage == BRANCH_LINKAGE) {
        return get_polymer_id(begin_atom) == get_polymer_id(end_atom);
    }
    return false;
}

static void assignSequentialChainIds(RDKit::RWMol& monomer_mol)
{
    std::unordered_map<std::string, unsigned int> chain_type_counts;
    std::vector<bool> visited(monomer_mol.getNumAtoms(), false);
    for (auto atom : monomer_mol.atoms()) {
        if (is_dummy_atom(atom) || visited[atom->getIdx()]) {
            continue;
        }

        const auto chain_type = getPolymerIdPrefix(atom);
        const auto polymer_id =
            fmt::format("{}{}", chain_type, ++chain_type_counts[chain_type]);

        std::vector<RDKit::Atom*> stack{atom};
        std::vector<RDKit::Atom*> component;
        visited[atom->getIdx()] = true;
        while (!stack.empty()) {
            auto current = stack.back();
            stack.pop_back();
            component.push_back(current);

            for (const auto bond : monomer_mol.atomBonds(current)) {
                auto other = bond->getOtherAtom(current);
                if (is_dummy_atom(other) || visited[other->getIdx()] ||
                    !bondDefinesPolymerComponent(bond)) {
                    continue;
                }
                visited[other->getIdx()] = true;
                stack.push_back(other);
            }
        }

        for (auto component_atom : component) {
            setPolymerId(component_atom, polymer_id);
        }
    }
}

static void renumberResidues(RDKit::RWMol& monomer_mol,
                             std::string_view polymer_id)
{
    const auto chain = get_polymer(monomer_mol, polymer_id);
    int residue_number = 1;
    for (const auto atom_idx : chain.atoms) {
        setResidueNumber(monomer_mol.getAtomWithIdx(atom_idx), residue_number);
        ++residue_number;
    }
}

bool isValidChain(const RDKit::RWMol& monomer_mol, std::string_view polymer_id)
{
    // Check that the residue ordering is valid for this polymer. The residues
    // should be in connectivity order
    const auto chain = get_polymer(monomer_mol, polymer_id);
    auto last_residue = chain.atoms[0];
    for (size_t i = 1; i < chain.atoms.size(); ++i) {
        const auto bond =
            monomer_mol.getBondBetweenAtoms(last_residue, chain.atoms[i]);
        if (bond == nullptr || !bondBelongsToPolymer(bond, polymer_id) ||
            !isResidueOrderingLinkage(bond)) {
            return false;
        }

        // Bond direction should be in the same order as residues
        if (get_residue_number(bond->getBeginAtom()) >
                get_residue_number(bond->getEndAtom()) &&
            chain.atoms[i] != bond->getEndAtomIdx()) {
            return false;
        }

        auto linkage = bond->getProp<std::string>(LINKAGE);
        if (linkage == BACKBONE_LINKAGE) {
            last_residue = chain.atoms[i];
        } else if (linkage != BRANCH_LINKAGE) {
            return false;
        }
    }
    return true;
}

RDKit::Atom* findChainBegin(RDKit::RWMol& monomer_mol,
                            std::string_view polymer_id)
{
    // Find the beginning of the chain by starting at an arbirtary atom
    // and following the backbone backwards until the 'source' (beginning of the
    // chain) is found. If the beginning of the chain is in a cycle, then the
    // last discovered atom will be made the beginning of the chain.
    RDKit::Atom* chain_begin = nullptr;
    for (auto atom : monomer_mol.atoms()) {
        if (!is_dummy_atom(atom) && get_polymer_id(atom) == polymer_id) {
            chain_begin = atom;
            break;
        }
    }
    if (chain_begin == nullptr) {
        throw std::runtime_error(
            fmt::format("No monomers found for polymer {}", polymer_id));
    }

    std::vector<bool> seen(monomer_mol.getNumAtoms(), 0);
    bool updated = true;
    while (updated) {
        updated = false;
        seen[chain_begin->getIdx()] = true;
        for (const auto bond : monomer_mol.atomBonds(chain_begin)) {
            auto other = bond->getOtherAtom(chain_begin);
            if (!bondBelongsToPolymer(bond, polymer_id) ||
                !isResidueOrderingLinkage(bond)) {
                continue;
            } else if (seen[other->getIdx()]) {
                // this is a loop
                continue;
            }
            // Bonds are always oriented so that the beginAtom->endAtom matches
            // the direction of the chain. If this atom is the 'end' of the
            // bond, it is not the beginning of the chain, so follow the parent
            if (bond->getEndAtom() == chain_begin) {
                chain_begin = other;
                updated = true;
                break;
            }
        }
    }
    return chain_begin;
}

void orderResidues(RDKit::RWMol& monomer_mol, std::string_view polymer_id)
{
    // Find the beginning of the chain (must be a backbone monomer)
    auto chain_begin = findChainBegin(monomer_mol, polymer_id);

    // Now re-order the residues beginning at chain_begin
    std::vector<RDKit::Atom*> queue;
    std::vector<bool> visited(monomer_mol.getNumAtoms(), 0);
    queue.push_back(chain_begin);
    visited[chain_begin->getIdx()] = true;

    int current_res_idx = 1;
    while (!queue.empty()) {
        auto current = queue.back();
        queue.pop_back();
        setResidueNumber(current, current_res_idx);
        ++current_res_idx;

        // When ordering residues, sidechain monomers should come before
        // backbone monomers, which is more specific then a regular BFS
        // ordering. For example: A.B(X)C should be ordered as A, B, X, C
        // instead of A, B, C, X
        for (const auto bond : monomer_mol.atomBonds(current)) {
            auto other = bond->getOtherAtom(current);
            if (!bondBelongsToPolymer(bond, polymer_id) ||
                !isResidueOrderingLinkage(bond) ||
                bond->getEndAtom() == current || visited[other->getIdx()]) {
                continue;
            }
            auto linkage = bond->getProp<std::string>(LINKAGE);
            if (linkage == BRANCH_LINKAGE) {
                visited[other->getIdx()] = true;
                setResidueNumber(other, current_res_idx);
                ++current_res_idx;
            } else if (linkage == BACKBONE_LINKAGE) {
                visited[other->getIdx()] = true;
                queue.push_back(other);
            }
        }
    }
}

void assignChains(RDKit::RWMol& monomer_mol)
{
    monomer_mol.setProp("HELM_MODEL", true);

    assignSequentialChainIds(monomer_mol);

    auto chain_ids = get_polymer_ids(monomer_mol);
    for (const auto& chain_id : chain_ids) {
        if (!isValidChain(monomer_mol, chain_id)) {
            orderResidues(monomer_mol, chain_id);
        }
        renumberResidues(monomer_mol, chain_id);
    }

    // Determine and mark the 'connection bonds'
    constexpr bool include_dative_bonds = true;
    ::RDKit::MolOps::findSSSR(monomer_mol, /*res =*/nullptr,
                              include_dative_bonds);

    // get atom rings that belong to a single polymer
    const auto& bnd_rings = monomer_mol.getRingInfo()->bondRings();

    for (const auto& ring : bnd_rings) {
        if (std::ranges::all_of(ring, [&](const auto& idx) {
                auto begin_at = monomer_mol.getBondWithIdx(idx)->getBeginAtom();
                auto end_at = monomer_mol.getBondWithIdx(idx)->getEndAtom();
                return get_polymer_id(begin_at) == get_polymer_id(end_at);
            })) {
            // break this ring -- find bond between residue #s with largest
            // difference
            unsigned int connection_bond = monomer_mol.getNumBonds();
            int max_diff = 0;
            for (const auto& idx : ring) {
                const auto bond = monomer_mol.getBondWithIdx(idx);
                auto begin_at = bond->getBeginAtom();
                auto end_at = bond->getEndAtom();
                int diff =
                    get_residue_number(begin_at) - get_residue_number(end_at);
                if (std::abs(diff) > max_diff) {
                    connection_bond = bond->getIdx();
                    max_diff = std::abs(diff);
                }
            }
            if (connection_bond != monomer_mol.getNumBonds()) {
                std::string linkage =
                    monomer_mol.getBondWithIdx(connection_bond)
                        ->getProp<std::string>(LINKAGE);
                monomer_mol.getBondWithIdx(connection_bond)
                    ->setProp(CUSTOM_BOND, linkage);
            } else {
                // temporary error handling
                throw std::runtime_error("Could not find connection bond");
            }
        }
    }
    for (auto bond : monomer_mol.bonds()) {
        if (get_polymer_id(bond->getBeginAtom()) !=
            get_polymer_id(bond->getEndAtom())) {
            std::string linkage = bond->getProp<std::string>(LINKAGE);
            bond->setProp(CUSTOM_BOND, linkage);
        }
    }
}

bool attachmentPointIsUsed(const RDKit::Atom& monomer,
                           const std::string& attachment_point)
{
    if (attachment_point.size() < 2 || attachment_point.front() != 'R') {
        throw std::invalid_argument(fmt::format(
            "Unsupported attachment point '{}'. Attachment points are defined "
            "as R#, where # is an unsigned positive number",
            attachment_point));
    }

    return getAttachmentPointUseCount(&monomer, attachment_point) > 0;
}

void validateAttachmentPoints(const RDKit::Atom& monomer,
                              const MonomerDatabase* monomer_db)
{
    fmt::memory_buffer errors;
    AttachmentPointCache cache;
    validateAtomAttachmentPoints(&monomer, errors, monomer_db, cache);

    if (errors.size() != 0) {
        throw std::runtime_error(std::string{errors.data(), errors.size()});
    }
}

void validateAttachmentPoints(const RDKit::ROMol& mol,
                              const MonomerDatabase* monomer_db)
{
    fmt::memory_buffer errors;
    AttachmentPointCache cache;

    for (auto monomer : mol.atoms()) {
        validateAtomAttachmentPoints(monomer, errors, monomer_db, cache);
    }

    if (errors.size() != 0) {
        throw std::runtime_error(std::string{errors.data(), errors.size()});
    }
}

} // namespace schrodinger::rdkit_extensions
