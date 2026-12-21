#include "schrodinger/rdkit_extensions/monomer_database.h"

#include <algorithm>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <ranges>
#include <regex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_set>

#include <boost/algorithm/string.hpp>
#include <boost/filesystem.hpp>
#include <boost/functional/hash.hpp>
#include <boost/json.hpp>
#include <boost/noncopyable.hpp>
#include <boost/system/system_error.hpp>

#include <queue>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <rdkit/GraphMol/RDKitBase.h>
#include <rdkit/GraphMol/MolOps.h>
#include <rdkit/GraphMol/QueryAtom.h>
#include <rdkit/GraphMol/QueryOps.h>
#include <rdkit/GraphMol/ChemReactions/Reaction.h>
#include <rdkit/GraphMol/ChemReactions/ReactionParser.h>
#include <rdkit/GraphMol/SmilesParse/SmilesParse.h>
#include <rdkit/GraphMol/SmilesParse/SmilesWrite.h>
#include <rdkit/GraphMol/Substruct/SubstructMatch.h>

#include "sqlite3.h"

#include "schrodinger/rdkit_extensions/capture_rdkit_log.h"
#include "schrodinger/rdkit_extensions/lru_cache.h"
#include "schrodinger/rdkit_extensions/monomer_attachment_points.h"
#include "schrodinger/rdkit_extensions/monomer_mol.h" // ChainType
#include "schrodinger/rdkit_extensions/monomer_core_query.h"
#include "schrodinger/rdkit_extensions/monomer_db_schema.h"
#include "schrodinger/rdkit_extensions/monomer_db_default_monomers.h"
#include "schrodinger/rdkit_extensions/monomer_utils.h"
#include "schrodinger/rdkit_extensions/molops.h"
#include "schrodinger/rdkit_extensions/stereochemistry.h"

using managed_db_t = std::unique_ptr<sqlite3, decltype(&sqlite3_close_v2)>;
using managed_stmt_t =
    std::unique_ptr<sqlite3_stmt, decltype(&sqlite3_finalize)>;

namespace
{
using schrodinger::rdkit_extensions::ChainType;
using schrodinger::rdkit_extensions::MonomerInfo;

// The maximum number of getMonomerInfo results to cache
constexpr std::size_t MONOMER_INFO_CACHE_SIZE = 100;

constexpr std::pair<std::string_view, ChainType> unknown_residues[] = {
    {"X", ChainType::PEPTIDE}, {"N", ChainType::RNA}};

std::optional<std::string> reserved_symbol_error(std::string_view symbol,
                                                 std::string_view polymer_type)
{
    for (const auto& [reserved, chain_type] : unknown_residues) {
        if (symbol == reserved && polymer_type == toString(chain_type)) {
            return fmt::format(
                "{} symbol '{}' is reserved for an unknown residue",
                polymer_type, symbol);
        }
    }
    return std::nullopt;
}

constexpr std::string_view monomer_defs_table{"monomer_definitions"};
constexpr std::string_view analog_column{"NATURAL_ANALOG"};
constexpr std::string_view author_column{"AUTHOR"};
constexpr std::string_view core_column{"CORE_SMILES"};
constexpr std::string_view monomer_type_column{"MONOMER_TYPE"};
constexpr std::string_view name_column{"NAME"};
constexpr std::string_view pdb_code_column{"PDBCODE"};
constexpr std::string_view polymer_type_column{"POLYMER_TYPE"};
constexpr std::string_view smiles_column{"SMILES"};
constexpr std::string_view rgroups_column{"RGROUPS"};
constexpr std::string_view symbol_column{"SYMBOL"};

// Legacy column names that we need to temporarily support for backwards
// compatibility, no underscores between words
constexpr std::string_view legacy_analog_column{"NATURALANALOG"};
constexpr std::string_view legacy_monomer_type_column{"MONOMERTYPE"};
constexpr std::string_view legacy_polymer_type_column{"POLYMERTYPE"};

inline const char* _sqlite3_column_cstring(sqlite3_stmt* stmt, int idx)
{
    auto result = sqlite3_column_text(stmt, idx);
    if (result == nullptr) {
        return "";
    }
    return reinterpret_cast<const char*>(result);
}

// Execute a SQL statement on the DB. No results are expected or parsed
void execute_sql_on(sqlite3* db, std::string_view sql)
{
    char* errmsg = nullptr;
    if (auto rc = sqlite3_exec(db, sql.data(), nullptr, nullptr, &errmsg);
        rc != SQLITE_OK) {
        if (errmsg != nullptr) {
            std::string excmsg{errmsg};
            sqlite3_free(errmsg);
            throw std::runtime_error(excmsg);
        }
        throw std::runtime_error("Unknown error when running sql statement.");
    }
}

// Creates a new SQLite DB file. If db_file == nullptr, then we create
// an in-memory DB.
managed_db_t create_empty_monomer_db()
{
    constexpr auto db_flags =
        SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE | SQLITE_OPEN_MEMORY;

    sqlite3* _db = nullptr;
    if (auto rc = sqlite3_open_v2(":memory:", &_db, db_flags, nullptr);
        rc != SQLITE_OK) {
        throw std::runtime_error("Could not create an in-memory monomer DB.");
    }

    managed_db_t db(_db, &sqlite3_close_v2);

    try {
        execute_sql_on(db.get(), create_monomer_definitions_table_sql.data());
    } catch (const std::runtime_error& e) {
        throw std::runtime_error(fmt::format(
            "Could not create the monomer DB schema: {}", e.what()));
    }

    return db;
}

// Create an empty db and populate the "core" table with the default monomers
managed_db_t create_default_monomers_db()
{
    auto db = create_empty_monomer_db();
    try {
        // The MSVC compiler limits the maximum literal string size to 16Kb,
        // So we have to split this into chunks
        for (const auto& chunk : create_default_monomers) {
            execute_sql_on(db.get(), chunk);
        }
    } catch (const std::runtime_error& e) {
        throw std::runtime_error(fmt::format(
            "Could not insert the default monomer definitions into the DB: {}",
            e.what()));
    }

    return db;
}

// Convenience functions to convert values to std::string
// and trim whitespace in the process
inline std::string convert(const boost::json::value& value)
{
    auto ret = value_to<std::string>(value);
    boost::trim(ret);
    return ret;
}
inline std::string convert(const char* value)
{
    std::string ret{value};
    boost::trim(ret);
    return ret;
}

template <class T>
inline void assign_monomer_info(MonomerInfo& m, std::string key, const T& value)
{
    boost::to_upper(key);
    if (key == symbol_column) {
        m.symbol = convert(value);
    } else if (key == polymer_type_column ||
               key == legacy_polymer_type_column) {
        m.polymer_type = convert(value);
    } else if (key == analog_column || key == legacy_analog_column) {
        m.natural_analog = convert(value);
    } else if (key == smiles_column) {
        m.smiles = convert(value);
    } else if (key == core_column) {
        m.core_smiles = convert(value);
    } else if (key == name_column) {
        m.name = convert(value);
    } else if (key == monomer_type_column ||
               key == legacy_monomer_type_column) {
        m.monomer_type = convert(value);
    } else if (key == author_column) {
        m.author = convert(value);
    } else if (key == pdb_code_column) {
        m.pdbcode = convert(value);
    } else if (key == rgroups_column) {
        m.rgroups = convert(value);
    } else {
        auto msg = fmt::format("unknown field: '{}'", key);
        throw std::runtime_error(msg);
    }
}

inline std::vector<MonomerInfo> json_to_monomer_vector(std::string_view json)
{
    boost::json::value parsed = boost::json::parse(json);
    return boost::json::value_to<std::vector<MonomerInfo>>(parsed);
}

// Read every column of the statement's current row into a MonomerInfo
[[nodiscard]] MonomerInfo read_monomer_info_row(sqlite3_stmt* stmt)
{
    MonomerInfo m;
    for (int i = 0; i < sqlite3_column_count(stmt); ++i) {
        auto key = sqlite3_column_name(stmt, i);
        auto value = _sqlite3_column_cstring(stmt, i);
        assign_monomer_info(m, key, value);
    }
    return m;
}

template <class value_getter_t> [[nodiscard]] auto
get_info_from_database(sqlite3* custom_monomers_db, sqlite3* core_monomers_db,
                       const std::string& sql,
                       value_getter_t return_val_converter,
                       std::optional<std::string> parameter = std::nullopt)
{
    // If present, parameter is bound to the statement's first "?" placeholder.
    sqlite3_stmt* stmt = nullptr;
    for (sqlite3* db : {custom_monomers_db, core_monomers_db}) {
        if (db != nullptr &&
            sqlite3_prepare_v2(db, sql.c_str(), -1, &stmt, NULL) == SQLITE_OK) {
            managed_stmt_t statement(stmt, &sqlite3_finalize);

            if (parameter && sqlite3_bind_text(stmt, 1, parameter->c_str(), -1,
                                               SQLITE_TRANSIENT) != SQLITE_OK) {
                throw std::runtime_error(fmt::format(
                    "Error binding monomer symbol: {}", sqlite3_errmsg(db)));
            }

            // NOTE: Return the first result you see
            if (auto rc = sqlite3_step(stmt);
                rc != SQLITE_DONE && rc != SQLITE_OK) {
                return return_val_converter(stmt);
            };
        }
    }

    // this is an easier way to return nullopt from this templated function
    return std::invoke_result_t<value_getter_t, sqlite3_stmt*>{};
}

std::vector<std::string> get_table_fields(sqlite3* db)
{
    constexpr const char* describe_tbl_cmd =
        "PRAGMA table_info(monomer_definitions);";

    auto column_names_getter = [](sqlite3_stmt* stmt) {
        std::vector<std::string> column_names;
        for (auto rc = sqlite3_step(stmt); rc == SQLITE_ROW;
             rc = sqlite3_step(stmt)) {
            // the column name is always the second field in each
            // row returned by table_info
            column_names.emplace_back(_sqlite3_column_cstring(stmt, 1));
        }
        return column_names;
    };

    return get_info_from_database(db, nullptr, describe_tbl_cmd,
                                  column_names_getter);
}

std::optional<std::string>
bind_and_execute_stmt(sqlite3* db, sqlite3_stmt* stmt, const MonomerInfo& m)
{

    // Bind values to the prepared statement (1-indexed)
    // clang-format off
    sqlite3_bind_text(stmt, 1, m.symbol.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 2, m.polymer_type.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 3, m.natural_analog.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 4, m.smiles.value().c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 5, m.core_smiles.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 6, m.name.value().c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 7, m.monomer_type.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 8, m.author.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 9, m.pdbcode.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    sqlite3_bind_text(stmt, 10, m.rgroups.value_or("").c_str(), -1, SQLITE_TRANSIENT);
    // clang-format on

    std::optional<std::string> ret;
    if (auto rc = sqlite3_step(stmt); rc != SQLITE_DONE) {
        ret.emplace(
            fmt::format("Error storing monomer info: {}", sqlite3_errmsg(db)));
    }

    sqlite3_reset(stmt);

    return ret;
}

template <class T> std::string
get_monomer_query_sql(schrodinger::rdkit_extensions::ChainType polymer_type,
                      const T& selected)
{
    static constexpr std::string_view template_{
        "SELECT {0} FROM {4} WHERE {1}='{2}' AND {3}=?;"};

    auto type_value = schrodinger::rdkit_extensions::toString(polymer_type);

    return fmt::format(template_, selected, polymer_type_column, type_value,
                       symbol_column, monomer_defs_table);
}

std::pair<std::string, std::string>
canonicalize_monomer_smiles(const char* smiles,
                            const char* original_core_smiles = "")
{
    using namespace RDKit::v2::SmilesParse;
    static const SmilesParserParams read_params{.removeHs = false,
                                                .replacements = {}};
    static const RDKit::SmilesWriteParams write_params;
    constexpr auto cx_flags = RDKit::SmilesWrite::CXSmilesFields::CX_ATOM_PROPS;

    // Canonicalization changes depending on whether we use legacy or
    // modern stereo, so force modern stereo here.
    schrodinger::rdkit_extensions::UseModernStereoPerception use_modern_stereo;

    auto mol = MolFromSmiles(smiles, read_params);
    if (mol == nullptr) {
        auto msg = fmt::format(
            "Error: canonicalization failed, failed to parse SMILES '{}'.",
            smiles);
        throw std::runtime_error(msg);
    }

    // we want to keep atom properties for the pdb atom names.
    auto new_smiles = RDKit::MolToCXSmiles(*mol, write_params, cx_flags);

    // Remove the transformation below once
    // https://github.com/rdkit/rdkit/issues/8664 is fixed
    static const std::regex map_number_regex{
        R"regex(\d+\.molAtomMapNumber\.\d+)regex"};
    static const std::regex consecutive_separators{R"regex(::)regex"};
    new_smiles = std::regex_replace(new_smiles, map_number_regex, "");
    while (new_smiles.find("::") != std::string::npos) {
        new_smiles =
            std::regex_replace(new_smiles, consecutive_separators, ":");
    }
    constexpr std::string_view empty_atom_props = " |atomProp:|";
    if (auto pos = new_smiles.find(empty_atom_props);
        pos != std::string::npos) {
        new_smiles = new_smiles.substr(0, pos);
    }

    std::string core_smiles;
    if (original_core_smiles != nullptr && original_core_smiles[0] != '\0') {
        core_smiles = original_core_smiles;
    } else {
        // Derive CORE_SMILES from the canonicalized SMILES when the user did
        // not supply one.
        auto core_mol = MolFromSmiles(new_smiles, read_params);
        core_mol->beginBatchEdit();
        for (auto atom : core_mol->atoms()) {
            if (atom->hasProp(RDKit::common_properties::molAtomMapNumber)) {
                core_mol->removeAtom(atom);
            }
        }
        core_mol->commitBatchEdit();
        core_smiles = RDKit::MolToSmiles(*core_mol);
    }

    return {new_smiles, core_smiles};
}

void canonicalize_db(sqlite3* db)
{
    constexpr std::string_view sql_select =
        "SELECT id, smiles, core_smiles FROM monomer_definitions ORDER BY id "
        "ASC;";
    constexpr std::string_view sql_update =
        "UPDATE monomer_definitions SET smiles=?, core_smiles=? WHERE id=?;";

    execute_sql_on(db, "BEGIN TRANSACTION;");

    try {
        sqlite3_stmt* select_stmt = nullptr;
        if (auto rc = sqlite3_prepare_v2(db, sql_select.data(), -1,
                                         &select_stmt, NULL);
            rc != SQLITE_OK) {
            auto msg =
                fmt::format("Error preparing SMILES canonicalization: {}",
                            sqlite3_errstr(rc));
            throw std::runtime_error(msg);
        }

        managed_stmt_t select_statement(select_stmt, &sqlite3_finalize);

        // Prepare the UPDATE statement with placeholders
        sqlite3_stmt* update_stmt = nullptr;
        if (auto rc = sqlite3_prepare_v2(db, sql_update.data(), -1,
                                         &update_stmt, NULL);
            rc != SQLITE_OK) {
            auto msg = fmt::format("Error preparing UPDATE statement: {}",
                                   sqlite3_errstr(rc));
            throw std::runtime_error(msg);
        }

        managed_stmt_t update_statement(update_stmt, &sqlite3_finalize);

        for (auto rc = sqlite3_step(select_stmt); rc == SQLITE_ROW;
             rc = sqlite3_step(select_stmt)) {

            // column numbers used here are dictated by sql_select
            auto id = sqlite3_column_int(select_stmt, 0);
            auto smiles = _sqlite3_column_cstring(select_stmt, 1);
            auto original_core_smiles = _sqlite3_column_cstring(select_stmt, 2);
            auto [new_smiles, new_core_smiles] =
                canonicalize_monomer_smiles(smiles, original_core_smiles);

            // Bind parameters to the UPDATE statement
            sqlite3_bind_text(update_stmt, 1, new_smiles.c_str(), -1,
                              SQLITE_TRANSIENT);
            sqlite3_bind_text(update_stmt, 2, new_core_smiles.c_str(), -1,
                              SQLITE_TRANSIENT);
            sqlite3_bind_int(update_stmt, 3, id);

            if (auto rc = sqlite3_step(update_stmt); rc != SQLITE_DONE) {
                throw std::runtime_error(fmt::format(
                    "Error updating monomer: {}", sqlite3_errmsg(db)));
            }

            sqlite3_reset(update_stmt);
        }

    } catch (const std::runtime_error& e) {
        execute_sql_on(db, "ROLLBACK;");
        throw e;
    }

    execute_sql_on(db, "COMMIT;");
}

std::pair<std::vector<std::string>, std::vector<std::string>>
insert_monomers_from_json(sqlite3* db, std::string_view json,
                          bool run_smiles_canonicalization = true)
{
    // Prepare the INSERT statement once for reuse
    static constexpr std::string_view insert_sql =
        "REPLACE INTO monomer_definitions ("
        "SYMBOL, POLYMER_TYPE, NATURAL_ANALOG, SMILES, CORE_SMILES, "
        "NAME, MONOMER_TYPE, AUTHOR, PDBCODE, RGROUPS) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?);";

    static constexpr const char* null = "(null)";

    auto create_log_message = [&](const MonomerInfo& m, unsigned monomer_idx,
                                  const std::string& msg) {
        return fmt::format(
            "Monomer definition {21}: {20}. data="
            "{{ {0}='{10}', {1}='{11}', {2}='{12}', {3}='{13}', "
            "{4}='{14}', {5}='{15}', {6}='{16}', {7}='{17}', "
            "{8}='{18}', {9}='{19}' }}.",
            //
            symbol_column, polymer_type_column, analog_column, smiles_column,
            core_column, name_column, monomer_type_column, author_column,
            pdb_code_column, rgroups_column,
            //
            m.symbol.value_or(null), m.polymer_type.value_or(null),
            m.natural_analog.value_or(null), m.smiles.value_or(null),
            m.core_smiles.value_or(null), m.name.value_or(null),
            m.monomer_type.value_or(null), m.author.value_or(null),
            m.pdbcode.value_or(null), m.rgroups.value_or(null),
            //
            msg, monomer_idx);
    };

    auto monomers = json_to_monomer_vector(json);

    sqlite3_stmt* raw_stmt = nullptr;
    if (auto rc =
            sqlite3_prepare_v2(db, insert_sql.data(), -1, &raw_stmt, nullptr);
        rc != SQLITE_OK) {
        throw std::runtime_error(fmt::format(
            "Error preparing insert statement: {}", sqlite3_errstr(rc)));
    }
    managed_stmt_t stmt(raw_stmt, &sqlite3_finalize);

    // Insert all rows in the same transaction
    execute_sql_on(db, "BEGIN TRANSACTION;");

    std::vector<std::string> succeeded;
    std::vector<std::string> failed;

    unsigned i = 0;
    for (auto& m : monomers) {
        ++i;
        if (!m.areRequiredFieldsPopulated()) {
            failed.push_back(create_log_message(
                m, i, "monomer is missing required field(s)"));
            continue;
        }

        if (auto error = reserved_symbol_error(*m.symbol, *m.polymer_type)) {
            failed.push_back(create_log_message(m, i, *error));
            continue;
        }

        // SMILES and NAME must be unique, so we require them to be specified.
        // We also require PolymerType and Symbol combinations to be unique,
        // but we don't require them to be non-empty. This restriction will be
        // enforced by the SQLite schema.
        if (m.name->empty()) {
            failed.push_back(
                create_log_message(m, i, "monomer must have a non-empty name"));
            continue;
        }
        if (m.smiles->empty()) {
            failed.push_back(create_log_message(
                m, i, "definition must have a non-empty SMILES"));
            continue;
        }

        // From here on, note that some of the reported fields (smiles,
        // core_smiles, pdbcode) may be different from the original inputs.

        if (run_smiles_canonicalization) {
            try {
                // Canonicalize SMILES and derive CORE_SMILES only when the user
                // did not supply it.
                auto [new_smiles, new_core_smiles] =
                    canonicalize_monomer_smiles(
                        m.smiles.value().c_str(),
                        m.core_smiles.value_or("").c_str());
                m.smiles = new_smiles;
                m.core_smiles = new_core_smiles;
            } catch (const std::runtime_error&) {
                failed.push_back(create_log_message(
                    m, i, "Could not canonicalize monomer SMILES"));
                continue;
            }
        }

        if (!m.pdbcode.has_value()) {
            m.pdbcode = "UNL";
        }

        auto ret = bind_and_execute_stmt(db, stmt.get(), m);
        if (ret.has_value()) {
            // Insertion failed; store the error message
            failed.push_back(create_log_message(m, i, *ret));
            continue;
        }

        // Monomer insertion succeeded
        succeeded.push_back(create_log_message(m, i, "inserted successfully"));
    }

    execute_sql_on(db, "COMMIT;");
    return std::make_pair(succeeded, failed);
}

/// Generate a few common tautomers from a SMILES
std::queue<boost::shared_ptr<RDKit::RWMol>>
enumerate_tautomers(const std::string& smiles)
{
    using namespace RDKit::v2::SmilesParse;
    using namespace RDKit::v2::ReactionParser;
    const static SmilesParserParams p{.removeHs = false, .replacements = {}};

    static auto rxns = []() {
        std::vector<std::unique_ptr<RDKit::ChemicalReaction>> rxns;
        // Just a few patterns cover most of the observed tautomer
        // inconsistencies in ChEMBL, and applying them this way is much
        // faster than using the RDKit tautomer canonicalizer. But this
        // approach is still imperfect and incomplete.
        for (auto smarts :
             {"[nH:1]:[c;!$(*=*):2]:[n0:3]>>[nH0:1]:[c:2]:[nH:3]",
              "[NH:1]-[C:2]=[NH:3]>>[NH0:1]=[C:2]-[NH2:3]",
              "[NH2:1]-[C:2]=[NH0:3]>>[NH1:1]=[C:2]-[NH1:3]",
              "[NH1:1]-[C:2]=[CH2:3]>>[NH0:1]=[C:2]-[CH3:3]",
              "[NH0:1]=[C:2]-[CH3:3]>>[NH1:1]-[C:2]=[CH2:3]",
              "[NH1:1]-[C:2]=[CH1:3]>>[NH0:1]=[C:2]-[CH2:3]",
              "[NH0:1]=[C:2]-[CH2:3]-[*:4]>>[NH1:1]/[C:2]=[CH1:3]/[*:4]",
              "[NH0:1]=[C:2]-[CH2:3]-[*:4]>>[NH1:1]/[C:2]=[CH1:3]\\[*:4]"}) {
            rxns.push_back(ReactionFromSmarts(smarts));
            rxns.back()->initReactantMatchers();
        }
        return rxns;
    }();

    std::queue<boost::shared_ptr<RDKit::RWMol>> q;
    q.emplace(MolFromSmiles(smiles, p));
    schrodinger::rdkit_extensions::neutralizeAtoms(*q.front());
    for (auto& rxn : rxns) {
        for (auto& prods : rxn->runReactants({q.front()})) {
            q.push(boost::make_shared<RDKit::RWMol>(*prods[0]));
        }
    }
    return q;
}

// Enumerates all possible SMILES variations by replacing atom map numbers
// with either the mapped atom or a dummy atom (element 0)
std::vector<std::string> enumerate_smiles(const std::string& smiles)
{
    using namespace RDKit::v2::SmilesParse;

    static RDKit::Atom dummy_atom(0);

    std::vector<std::string> enumerated_smiles;

    auto q = enumerate_tautomers(smiles);

    while (!q.empty()) {
        auto mol = std::move(q.front());
        q.pop();

        bool found_mapnum = false;
        for (const auto& atom : mol->atoms()) {
            if (atom->hasProp(RDKit::common_properties::molAtomMapNumber)) {
                found_mapnum = true;

                // Clear the map number: We don't want them to be
                // in the final SMILES, and pushing a copy of the
                // modified molecule back onto the queue.
                atom->clearProp(RDKit::common_properties::molAtomMapNumber);
                q.emplace(new RDKit::RWMol(*mol));

                // Now, replace the atom with a dummy, and push
                // the mol back onto the queue.
                mol->replaceAtom(atom->getIdx(), &dummy_atom);
                q.push(std::move(mol));

                // Only handle one map number at a time
                break;
            }
        }

        // This mol has been fully enumerated, so push the SMILES
        // to the output vector.
        if (!found_mapnum) {
            // The mols we check against have all Hs removed.
            try {
                RDKit::MolOps::removeAllHs(*mol);
            } catch (const RDKit::MolSanitizeException&) {
                continue;
            }
            enumerated_smiles.push_back(RDKit::MolToSmiles(*mol));
        }
    }

    return enumerated_smiles;
}

/**
 * A key used to decide whether two monomer SMILES describe the same monomer,
 * regardless of how each one was written. Two monomers match if their
 * structures are identical and, for every attachment point where both
 * signatures have an entry in leaving_groups, those entries are identical.
 * Created by get_monomer_smiles_signature().
 */
struct monomer_smiles_signature_t {
    /// Canonical CXSMILES of the monomer, with every attachment point written
    /// as an R-group dummy atom (i.e. with leaving atoms replaced by dummy
    /// atoms). The only CXSMILES data included is AND/OR stereo groups.
    std::string structure;

    /// Explicit leaving atoms, keyed by attachment point number. Each value
    /// is the leaving atom's "<atomic number>/<isotope>/<radical electrons>".
    /// Charges and hydrogens on leaving atoms are deliberately omitted so that
    /// differences in protonation state don't prevent a match. Attachment
    /// points without an explicit leaving atom (i.e. ones written as a
    /// wildcard or as an _R label on a core atom) have no entry.
    std::map<unsigned int, std::string> leaving_groups;
};

/**
 * Compute the signature used to decide whether two monomer SMILES describe
 * the same monomer. Unlike canonicalize_monomer_smiles(), which produces the
 * SMILES that is stored in the database, this function discards information
 * that findMonomerBySmiles() treats as irrelevant, so its output is only
 * suitable for comparisons. Specifically:
 *  - Attachment points written as atom maps (e.g. [OH:2]), numbered wildcards
 *    (e.g. [2*]), or CXSMILES _R atom labels (e.g. |$;_R2$|) all give the
 *    same signature. An _R label on a core atom (as opposed to on a leaving
 *    atom) is treated as an attachment point with no leaving group.
 *  - Hydrogens that are not attachment points are removed (subject to
 *    RDKit's default removeHs rules).
 *  - Absolute stereo groups and all other CXSMILES data except AND/OR stereo
 *    groups (e.g. PDB atom names stored as atom properties) are omitted.
 *
 * @param smiles The monomer SMILES or CXSMILES
 * @return The signature, or std::nullopt if the SMILES cannot be parsed or
 * sanitized, if two atoms use the same attachment point number, or if a
 * leaving atom is not bonded to exactly one non-hydrogen atom.
 */
std::optional<monomer_smiles_signature_t>
get_monomer_smiles_signature(const std::string& smiles)
{
    // The canonical SMILES in the signature changes depending on whether we
    // use legacy or modern stereo, so force modern stereo here. Otherwise,
    // changing the global setting after the signature cache is populated
    // could prevent stereo monomers from matching.
    schrodinger::rdkit_extensions::UseModernStereoPerception use_modern_stereo;

    RDKit::SmilesParserParams params;
    params.removeHs = false;
    std::unique_ptr<RDKit::RWMol> mol;
    try {
        mol.reset(RDKit::SmilesToMol(smiles, params));
    } catch (const std::exception&) {
        return std::nullopt;
    }
    if (!mol) {
        return std::nullopt;
    }

    // Keep hydrogen attachment atoms even when their number uses a CX label.
    for (auto* atom : mol->atoms()) {
        if (atom->getAtomicNum() == 1) {
            if (const auto number =
                    schrodinger::rdkit_extensions::get_attachment_point_num(
                        *atom)) {
                atom->setAtomMapNum(*number);
            }
        }
    }
    RDKit::MolOps::RemoveHsParameters remove_h_params;
    remove_h_params.removeMapped = false;
    RDKit::MolOps::removeHs(*mol, remove_h_params);

    std::vector<std::pair<unsigned int, unsigned int>> attachment_atoms;
    monomer_smiles_signature_t result;
    for (const auto* atom : mol->atoms()) {
        const auto number =
            schrodinger::rdkit_extensions::get_attachment_point_num(*atom);
        if (!number) {
            continue;
        }
        // A mapped leaving atom may carry an explicit hydrogen (e.g. [O:2][H]).
        // Apart from hydrogens, an attachment atom must have exactly one
        // neighbor in the monomer core.
        size_t non_hydrogen_neighbors = 0;
        for (const auto* neighbor : mol->atomNeighbors(atom)) {
            non_hydrogen_neighbors += neighbor->getAtomicNum() != 1;
        }
        const bool core_atom_label =
            atom->getAtomicNum() > 1 && atom->getAtomMapNum() == 0;
        if (!core_atom_label && non_hydrogen_neighbors != 1) {
            return std::nullopt;
        }
        attachment_atoms.emplace_back(*number, atom->getIdx());

        // Mapped explicit leaving groups are ignored when the other structure
        // leaves its corresponding attachment uncapped. When both structures
        // specify a leaving group, its element must agree. Hydrogens and
        // charges on the leaving atom are deliberately omitted so that
        // differences in protonation state don't prevent a match.
        if (!core_atom_label && atom->getAtomicNum() != 0) {
            result.leaving_groups[*number] =
                fmt::format("{}/{}/{}", atom->getAtomicNum(),
                            atom->getIsotope(), atom->getNumRadicalElectrons());
        }
    }
    std::ranges::sort(attachment_atoms);
    for (size_t i = 1; i < attachment_atoms.size(); ++i) {
        if (attachment_atoms[i - 1].first == attachment_atoms[i].first) {
            return std::nullopt;
        }
    }

    try {
        schrodinger::rdkit_extensions::
            replace_leaving_groups_with_attachment_point_dummies(*mol);
        RDKit::MolOps::sanitizeMol(*mol);
        // Unmarked stereocenters are already absolute. The editor may add an
        // explicit ABS group; it does not change their meaning. Retain AND/OR
        // groups, which do change the meaning of the stereochemistry.
        auto stereo_groups = mol->getStereoGroups();
        std::erase_if(stereo_groups, [](const auto& group) {
            return group.getGroupType() ==
                   RDKit::StereoGroupType::STEREO_ABSOLUTE;
        });
        mol->setStereoGroups(std::move(stereo_groups));
        const RDKit::SmilesWriteParams write_params;
        result.structure = RDKit::MolToCXSmiles(
            *mol, write_params,
            RDKit::SmilesWrite::CXSmilesFields::CX_ENHANCEDSTEREO);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    return result;
}
} // namespace

namespace schrodinger
{
namespace rdkit_extensions
{
bool is_unknown_monomer(std::string_view symbol, ChainType chain_type)
{
    return std::ranges::find(unknown_residues, std::pair{symbol, chain_type}) !=
           std::end(unknown_residues);
}

struct MonomerDatabase::monomer_smiles_candidate_t {
    MonomerID id;
    monomer_smiles_signature_t signature;

    /// Whether the monomer is its own natural analog, i.e. a standard monomer
    /// such as A or G
    bool is_standard;

    /// Whether the monomer's symbol is in the core database. This is true for
    /// a custom monomer that overrides a core monomer.
    bool is_core;
};

// this needs to live in the same namespace as MonomerInfo
static MonomerInfo tag_invoke(boost::json::value_to_tag<MonomerInfo>,
                              boost::json::value const& jv)
{
    MonomerInfo m;
    for (auto& [key, value] : jv.as_object()) {
        assign_monomer_info(m, key.data(), value);
    }

    return m;
}

std::optional<std::string> getMonomerDbPath()
{
#ifdef __EMSCRIPTEN__
    return std::nullopt;
#else
    auto custom_db_path = getenv(CUSTOM_MONOMER_DB_PATH_ENV_VAR.data());
    if (custom_db_path) {
        return std::make_optional<std::string>(custom_db_path);
    }
    return std::nullopt;
#endif
}

size_t MonomerInfo::getHash() const
{
    // The combination of polymer_type and symbol must be unique,
    // though both of them may be an empty string.
    static boost::hash<std::pair<std::string, std::string>> hasher;
    auto p = std::make_pair(polymer_type.value_or(""), symbol.value_or(""));

    return hasher(p);
}

/// Add any columns that are missing from the custom DB but present in
/// the current schema. This allows old databases to be loaded without
/// failing validation. ALTER TABLE ADD COLUMN only updates the schema
/// metadata and does not rewrite any data rows.
void migrate_db(sqlite3* db)
{
    auto columns = get_table_fields(db);
    if (std::ranges::find(columns, "RGROUPS") == columns.end()) {
        execute_sql_on(db, "ALTER TABLE monomer_definitions ADD COLUMN RGROUPS "
                           "TEXT DEFAULT '';");
    }
}

bool MonomerInfo::areRequiredFieldsPopulated() const
{
    return symbol.has_value() &&         //
           polymer_type.has_value() &&   //
           natural_analog.has_value() && //
           smiles.has_value() &&         //
           name.has_value() &&           //
           monomer_type.has_value() &&   //
           author.has_value();
}

void MonomerDatabase::loadMonomersFromSql(std::string_view sql)
{
    managed_db_t db = create_empty_monomer_db();

    execute_sql_on(db.get(), sql);

    if (auto missing_fields = check_db(db.get()); !missing_fields.empty()) {
        auto msg = fmt::format("Error loading SQL into DB: the following "
                               "required columns are missing: {}.",
                               fmt::join(missing_fields, ", "));
        throw std::runtime_error(msg);
    }

    if (auto custom_db_path = getMonomerDbPath(); custom_db_path.has_value()) {
        dumpToFile(db.get(), *custom_db_path);
    }

    // Canonicalize SMILES and derive CORE_SMILES only when it was not supplied.
    canonicalize_db(db.get());

    swap_custom_monomers_db(db.release());
    onDatabaseChanged();
}

std::pair<std::vector<std::string>, std::vector<std::string>>
MonomerDatabase::loadMonomersFromJson(std::string_view json,
                                      bool run_smiles_canonicalization)
{

    managed_db_t db = create_empty_monomer_db();

    auto result =
        insert_monomers_from_json(db.get(), json, run_smiles_canonicalization);

    if (auto custom_db_path = getMonomerDbPath(); custom_db_path.has_value()) {
        dumpToFile(db.get(), *custom_db_path);
    }

    swap_custom_monomers_db(db.release());
    onDatabaseChanged();

    return result;
}

std::pair<std::vector<std::string>, std::vector<std::string>>
MonomerDatabase::insertMonomersFromJson(std::string_view json)
{
    std::pair<std::vector<std::string>, std::vector<std::string>> result;
    if (m_custom_monomers_db == nullptr) {
        result = loadMonomersFromJson(json);
    } else {
        result = insert_monomers_from_json(m_custom_monomers_db, json);
        onDatabaseChanged();
    }
    return result;
}

void MonomerDatabase::loadMonomersFromSQLiteFile(
    boost::filesystem::path db_file)
{
    static constexpr std::string_view err_msg_template{
        "Problem opening database: '{}'"};
    sqlite3* _db = nullptr;
    if (auto rc = sqlite3_open_v2(db_file.string().c_str(), &_db,
                                  SQLITE_OPEN_READWRITE, nullptr);
        rc != SQLITE_OK) {
        throw std::runtime_error(
            fmt::format(err_msg_template, db_file.string()));
    }
    managed_db_t db(_db, &sqlite3_close_v2);

    // Migrate old databases that may be missing newer columns.
    migrate_db(db.get());

    if (auto missing_fields = check_db(db.get()); !missing_fields.empty()) {
        auto msg =
            fmt::format("Error loading DB file '{}': the following required "
                        "columns are missing: {}.",
                        db_file.string(), fmt::join(missing_fields, ", "));
        throw std::runtime_error(msg);
    }

    // Canonicalize SMILES and derive CORE_SMILES only when it was not supplied.
    canonicalize_db(db.get());

    swap_custom_monomers_db(db.release());
    onDatabaseChanged();
}

MonomerDatabase& MonomerDatabase::instance()
{
    static MonomerDatabase monomer_db;
    return monomer_db;
}

boost::signals2::scoped_connection MonomerDatabase::subscribeToChanges(
    const boost::signals2::signal<void()>::slot_type& callback)
{
    return boost::signals2::scoped_connection(
        m_database_changed.connect(callback));
}

MonomerDatabase::MonomerDatabase() :
    m_core_monomers_db{create_default_monomers_db().release()},
    m_monomer_info_cache{std::make_unique<LruCache<std::string, MonomerInfo>>(
        MONOMER_INFO_CACHE_SIZE)}
{
    if (auto path = getMonomerDbPath(); path.has_value()) {
        try {
            if (boost::filesystem::exists(*path)) {
                loadMonomersFromSQLiteFile(*path);
            }
        } catch (const std::runtime_error& e) {
            std::cerr << e.what() << std::endl;
        }
    }
}

MonomerDatabase::~MonomerDatabase()
{
    swap_custom_monomers_db(nullptr);
    if (m_core_monomers_db) {
        sqlite3_close_v2(m_core_monomers_db);
    }
}

void MonomerDatabase::swap_custom_monomers_db(sqlite3* db)
{
    std::swap(db, m_custom_monomers_db);
    if (db != nullptr) {
        sqlite3_close_v2(db);
    }
}

std::vector<std::string> MonomerDatabase::check_db(sqlite3* db) const
{
    auto ref_columns = get_table_fields(m_core_monomers_db);

    auto db_columns = get_table_fields(db);
    std::vector<std::string> missing_fields;
    for (auto&& col : ref_columns) {
        if (std::ranges::find(db_columns, col) == db_columns.end()) {
            missing_fields.push_back(std::move(col));
        }
    }
    if (!missing_fields.empty()) {
        return missing_fields;
    }

    // Apply the same whitespace trimming as read_monomer_info_row before
    // checking the symbol. Only read the two columns in the symbol index.
    constexpr auto sql = "SELECT SYMBOL, POLYMER_TYPE FROM monomer_definitions";
    sqlite3_stmt* stmt = nullptr;
    if (sqlite3_prepare_v2(db, sql, -1, &stmt, nullptr) != SQLITE_OK) {
        throw std::runtime_error(sqlite3_errmsg(db));
    }
    managed_stmt_t statement(stmt, &sqlite3_finalize);
    int rc;
    while ((rc = sqlite3_step(stmt)) == SQLITE_ROW) {
        if (auto error = reserved_symbol_error(
                convert(_sqlite3_column_cstring(stmt, 0)),
                convert(_sqlite3_column_cstring(stmt, 1)))) {
            throw std::runtime_error(*error);
        }
    }
    if (rc != SQLITE_DONE) {
        throw std::runtime_error(sqlite3_errmsg(db));
    }
    return {};
}

void MonomerDatabase::dumpToFile(sqlite3* db,
                                 boost::filesystem::path db_file) const
{
    constexpr const char* main_db = "main";
    constexpr auto db_flags = SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE;

    sqlite3* _db = nullptr;
    if (auto rc =
            sqlite3_open_v2(db_file.string().c_str(), &_db, db_flags, nullptr);
        rc != SQLITE_OK) {
        throw std::runtime_error("Could not create monomer DB file at " +
                                 db_file.string());
    }

    managed_db_t file_db(_db, &sqlite3_close_v2);

    // See Example 1 in https://sqlite.org/backup.html
    if (auto p_backup =
            sqlite3_backup_init(file_db.get(), main_db, db, main_db);
        p_backup != nullptr) {
        auto result = sqlite3_backup_step(p_backup, -1);

        // free the backup object
        sqlite3_backup_finish(p_backup);
        if (result == SQLITE_DONE) {
            return;
        }
    }

    auto errmsg = fmt::format("Error writing custom monomers to disk: {}.",
                              sqlite3_errmsg(file_db.get()));
    throw std::runtime_error(errmsg);
}

void MonomerDatabase::resetMonomerDefinitions()
{
    if (m_custom_monomers_db == nullptr) {
        // there are no custom definitions to reset, so nothing changes
        return;
    }
    swap_custom_monomers_db(nullptr);
    onDatabaseChanged();
}

std::vector<std::string> MonomerDatabase::getDbFields() const
{
    return get_table_fields(m_core_monomers_db);
}

opt_string_t MonomerDatabase::getMonomerSmiles(const std::string& monomer_id,
                                               ChainType polymer_type) const
{
    return getMonomerInfo(monomer_id, polymer_type).smiles;
}

std::optional<MonomerID>
MonomerDatabase::findMonomerBySmiles(const std::string& smiles,
                                     ChainType polymer_type) const
{
    std::optional<MonomerID> first;
    visitMonomersBySmiles(smiles, polymer_type, [&](const MonomerID& id) {
        first = id;
        return false;
    });
    return first;
}

std::vector<MonomerID>
MonomerDatabase::findAllMonomersBySmiles(const std::string& smiles,
                                         ChainType polymer_type) const
{
    std::vector<MonomerID> matches;
    visitMonomersBySmiles(smiles, polymer_type, [&](const MonomerID& id) {
        matches.push_back(id);
        return true;
    });
    return matches;
}

template <typename Visitor>
void MonomerDatabase::visitMonomersBySmiles(const std::string& smiles,
                                            ChainType polymer_type,
                                            Visitor visit) const
{
    const auto query = get_monomer_smiles_signature(smiles);
    if (!query) {
        return;
    }

    auto cache_it = m_monomer_smiles_signature_cache.find(polymer_type);
    if (cache_it == m_monomer_smiles_signature_cache.end()) {
        std::unordered_set<std::string> core_symbols;
        for (auto& info :
             getMonomers({m_core_monomers_db}, polymer_type, false)) {
            if (info.symbol) {
                core_symbols.insert(std::move(*info.symbol));
            }
        }
        std::vector<monomer_smiles_candidate_t> candidates;
        for (const auto& info : getActiveMonomersByPolymerType(polymer_type)) {
            if (!info.smiles) {
                continue;
            }
            if (const auto candidate =
                    get_monomer_smiles_signature(*info.smiles)) {
                candidates.push_back({MonomerID{*info.symbol, polymer_type},
                                      *candidate,
                                      info.natural_analog == info.symbol,
                                      core_symbols.contains(*info.symbol)});
            }
        }
        // When multiple library entries have an identical structure, prefer
        // standard monomers (e.g. A rather than a custom copy of alanine with
        // a natural analog of A), then monomers whose symbol is in the core
        // database, then the lexically first HELM symbol, which makes lookup
        // deterministic.
        std::ranges::sort(candidates, [](const auto& lhs, const auto& rhs) {
            return std::forward_as_tuple(!lhs.is_standard, !lhs.is_core,
                                         lhs.id.symbol) <
                   std::forward_as_tuple(!rhs.is_standard, !rhs.is_core,
                                         rhs.id.symbol);
        });
        cache_it = m_monomer_smiles_signature_cache
                       .emplace(polymer_type, std::move(candidates))
                       .first;
    }

    for (const auto& candidate : cache_it->second) {
        if (candidate.signature.structure != query->structure) {
            continue;
        }
        bool leaving_groups_match = true;
        for (const auto& [number, query_group] : query->leaving_groups) {
            const auto candidate_group =
                candidate.signature.leaving_groups.find(number);
            if (candidate_group != candidate.signature.leaving_groups.end() &&
                candidate_group->second != query_group) {
                leaving_groups_match = false;
                break;
            }
        }
        if (leaving_groups_match && !visit(candidate.id)) {
            return;
        }
    }
}

opt_string_t MonomerDatabase::getNaturalAnalog(const std::string& monomer_id,
                                               ChainType polymer_type) const
{
    auto sql = get_monomer_query_sql(polymer_type, analog_column);

    auto analog_getter = [](sqlite3_stmt* stmt) -> opt_string_t {
        return std::make_optional(_sqlite3_column_cstring(stmt, 0));
    };

    return get_info_from_database(m_custom_monomers_db, m_core_monomers_db, sql,
                                  analog_getter, boost::trim_copy(monomer_id));
}

[[nodiscard]] MonomerDatabase::helm_info_t
MonomerDatabase::getHelmInfo(const std::string& pdb_code) const
{
    auto get_sql_command = [&]() -> std::string {
        static constexpr std::string_view template_{
            "SELECT {0}, {1}, {2} FROM {5} WHERE {3}='{4}';"};

        return fmt::format(template_, symbol_column, polymer_type_column,
                           smiles_column, pdb_code_column, pdb_code,
                           monomer_defs_table);
    };

    auto helm_info_getter = [](sqlite3_stmt* stmt) -> helm_info_t {
        auto symbol = _sqlite3_column_cstring(stmt, 0);
        auto polymer_type = _sqlite3_column_cstring(stmt, 1);
        auto smiles = _sqlite3_column_cstring(stmt, 2);
        helm_info_t::value_type helm_info{symbol, smiles,
                                          toChainType(polymer_type)};
        return std::make_optional(helm_info);
    };

    return get_info_from_database(m_custom_monomers_db, m_core_monomers_db,
                                  get_sql_command(), helm_info_getter);
}

[[nodiscard]] opt_string_t
MonomerDatabase::getPdbCode(const std::string& monomer_id,
                            ChainType polymer_type) const
{
    auto sql = get_monomer_query_sql(polymer_type, pdb_code_column);

    auto pdb_code_getter = [](sqlite3_stmt* stmt) -> opt_string_t {
        if (sqlite3_column_type(stmt, 0) == SQLITE_NULL) {
            return std::nullopt;
        }
        return std::make_optional(_sqlite3_column_cstring(stmt, 0));
    };

    return get_info_from_database(m_custom_monomers_db, m_core_monomers_db, sql,
                                  pdb_code_getter,
                                  boost::trim_copy(monomer_id));
}

[[nodiscard]] std::string
MonomerDatabase::getMonomerDefinitions(bool include_core) const
{
    static constexpr std::string_view template_{
        "SELECT {0} FROM {1} ORDER BY id ASC;"};

    // We don't want "SELECT *", as that would include the "ID" column,
    // which is meaningless and not part of the MonomerInfo schema.
    auto columns = getDbFields();
    const auto sql =
        fmt::format(template_, fmt::join(columns, ", "), monomer_defs_table);

    boost::json::array monomers;

    sqlite3_stmt* stmt = nullptr;
    for (sqlite3* db : {include_core == true ? m_core_monomers_db : nullptr,
                        m_custom_monomers_db}) {
        if (db != nullptr &&
            sqlite3_prepare_v2(db, sql.c_str(), -1, &stmt, NULL) == SQLITE_OK) {
            managed_stmt_t statement(stmt, &sqlite3_finalize);

            for (auto rc = sqlite3_step(stmt); rc == SQLITE_ROW;
                 rc = sqlite3_step(stmt)) {

                boost::json::object obj;
                for (int i = 0; i < sqlite3_column_count(stmt); ++i) {
                    auto key = sqlite3_column_name(stmt, i);
                    obj[key] = _sqlite3_column_cstring(stmt, i);
                }
                monomers.push_back(obj);
            }
        }
    }

    return boost::json::serialize(monomers);
}

MonomerInfo MonomerDatabase::getMonomerInfo(const std::string& monomer_id,
                                            ChainType polymer_type) const
{
    const auto trimmed_id = boost::trim_copy(monomer_id);
    const auto cache_key =
        fmt::format("{}:{}", static_cast<int>(polymer_type), trimmed_id);
    if (const auto* cached = m_monomer_info_cache->get(cache_key)) {
        return *cached;
    }

    // We don't want "SELECT *", as that would include the "ID" column,
    // which is meaningless and not part of the MonomerInfo schema.
    auto fields = fmt::format("{}", fmt::join(getDbFields(), ", "));
    auto sql = get_monomer_query_sql(polymer_type, fields);

    auto monomer_info_getter =
        [](sqlite3_stmt* stmt) -> std::optional<MonomerInfo> {
        return read_monomer_info_row(stmt);
    };

    if (auto ret =
            get_info_from_database(m_custom_monomers_db, m_core_monomers_db,
                                   sql, monomer_info_getter, trimmed_id);
        ret.has_value()) {
        m_monomer_info_cache->put(cache_key, *ret);
        return *ret;
    }

    // if not found, return a MonomerInfo with just the type and symbol
    // set (symbol is trimmed). This combination of fields is what we
    // use to generate hashes, and each pair must be unique in the DB.
    MonomerInfo missing{
        .symbol = trimmed_id,
        .polymer_type = toString(polymer_type),
    };
    m_monomer_info_cache->put(cache_key, missing);
    return missing;
}

MonomerInfo
MonomerDatabase::getMonomerInfoBySmiles(const std::string& smiles) const
{
    auto fields = fmt::format("{}", fmt::join(getDbFields(), ", "));
    auto canonical_smiles = canonicalize_monomer_smiles(smiles.c_str()).first;
    // Escape apostrophes possible in CXSMILES
    auto escaped_smiles = boost::replace_all_copy(canonical_smiles, "'", "''");
    auto sql = fmt::format("SELECT {} FROM {} WHERE {}='{}';", fields,
                           monomer_defs_table, smiles_column, escaped_smiles);

    auto monomer_info_getter =
        [](sqlite3_stmt* stmt) -> std::optional<MonomerInfo> {
        return read_monomer_info_row(stmt);
    };

    if (auto ret = get_info_from_database(
            m_custom_monomers_db, m_core_monomers_db, sql, monomer_info_getter);
        ret.has_value()) {
        return *ret;
    }

    return MonomerInfo{
        .symbol = boost::trim_copy(smiles),
    };
}

void MonomerDatabase::canonicalizeSmilesFields(bool include_core)
{
    for (sqlite3* db : {include_core == true ? m_core_monomers_db : nullptr,
                        m_custom_monomers_db}) {
        if (db != nullptr) {
            canonicalize_db(db);
        }
    }
    onDatabaseChanged();
}

[[nodiscard]] MonomerDatabase::all_smiles_t
MonomerDatabase::getAllSMILES() const
{
    static constexpr const char* sql =
        "SELECT SMILES, SYMBOL, POLYMER_TYPE FROM monomer_definitions WHERE "
        "POLYMER_TYPE IN ('PEPTIDE', 'CHEM') ORDER BY id ASC;";

    all_smiles_t ret;

    for (sqlite3* db : {m_core_monomers_db, m_custom_monomers_db}) {
        if (db == nullptr) {
            continue;
        }
        sqlite3_stmt* stmt = nullptr;
        if (sqlite3_prepare_v2(db, sql, -1, &stmt, NULL) == SQLITE_OK) {
            managed_stmt_t statement(stmt, &sqlite3_finalize);

            for (auto rc = sqlite3_step(stmt); rc == SQLITE_ROW;
                 rc = sqlite3_step(stmt)) {

                auto smiles = _sqlite3_column_cstring(stmt, 0);
                auto symbol = _sqlite3_column_cstring(stmt, 1);
                auto polymer_type = _sqlite3_column_cstring(stmt, 2);

                ret.emplace_back(smiles,
                                 MonomerID{symbol, toChainType(polymer_type)});
            }
        }
    }

    return ret;
}

namespace
{

std::optional<AttachmentStereo> captureAttachmentStereo(
    const RDKit::ROMol& mol, const RDKit::Atom& atom,
    const std::unordered_map<unsigned int, unsigned int>& dummy_numbers)
{
    const auto tag = atom.getChiralTag();
    if (tag != RDKit::Atom::CHI_TETRAHEDRAL_CW &&
        tag != RDKit::Atom::CHI_TETRAHEDRAL_CCW) {
        return std::nullopt;
    }

    AttachmentStereo stereo{atom.getIdx(), tag, {}};
    for (const auto* bond : mol.atomBonds(&atom)) {
        const auto neighbor_idx = bond->getOtherAtomIdx(atom.getIdx());
        if (auto it = dummy_numbers.find(neighbor_idx);
            it != dummy_numbers.end()) {
            stereo.neighbors.push_back({it->second, true});
        } else {
            stereo.neighbors.push_back({neighbor_idx, false});
        }
    }
    return stereo;
}

unsigned int indexAfterRemoval(unsigned int idx,
                               const std::vector<unsigned int>& removed_indices)
{
    return idx - static_cast<unsigned int>(
                     std::lower_bound(removed_indices.begin(),
                                      removed_indices.end(), idx) -
                     removed_indices.begin());
}

void reindexAttachmentStereo(AttachmentStereo& stereo,
                             const std::vector<unsigned int>& removed_indices)
{
    stereo.atom_idx = indexAfterRemoval(stereo.atom_idx, removed_indices);
    for (auto& neighbor : stereo.neighbors) {
        if (!neighbor.is_rgroup) {
            neighbor.index = indexAfterRemoval(neighbor.index, removed_indices);
        }
    }
}

/**
 * Re-apply a chiral tag recorded by captureAttachmentStereo() after the
 * atom's bonds were rebuilt (a dummy removed and an R-group bonded in its
 * place). RDKit chiral tags are relative to bond order, so the tag is
 * inverted when the new bond order is an odd permutation of the original.
 * @return false if a recorded neighbor is missing from mol.
 */
template <typename ResolveNeighbor>
bool restoreAttachmentStereo(RDKit::RWMol& mol, unsigned int atom_idx,
                             const AttachmentStereo& stereo,
                             ResolveNeighbor resolve_neighbor)
{
    RDKit::INT_LIST original_bond_order;
    for (const auto& neighbor : stereo.neighbors) {
        const auto neighbor_idx = resolve_neighbor(neighbor);
        if (!neighbor_idx) {
            return false;
        }
        const auto* bond = mol.getBondBetweenAtoms(atom_idx, *neighbor_idx);
        if (!bond) {
            return false;
        }
        original_bond_order.push_back(static_cast<int>(bond->getIdx()));
    }
    auto* atom = mol.getAtomWithIdx(atom_idx);
    if (original_bond_order.size() != atom->getDegree()) {
        return false;
    }
    atom->setChiralTag(stereo.chiral_tag);
    if (atom->getPerturbationOrder(original_bond_order) % 2 != 0) {
        atom->invertChirality();
    }
    return true;
}

} // namespace

std::optional<CoreQuery> parseCoreQuery(const std::string& core_smiles)
{
    std::unique_ptr<RDKit::RWMol> core_mol(
        RDKit::SmilesToMol(core_smiles, 0, false));
    if (!core_mol) {
        return std::nullopt;
    }

    struct CoreDummy {
        unsigned int idx;
        unsigned int attach_idx;
        unsigned int number;
    };
    std::vector<CoreDummy> dummies;
    std::unordered_map<unsigned int, unsigned int> dummy_numbers;
    for (auto* atom : core_mol->atoms()) {
        if (atom->getAtomicNum() != 0) {
            continue;
        }
        std::string label;
        atom->getPropIfPresent(RDKit::common_properties::atomLabel, label);
        // CORE_SMILES atomLabel has the number as element 3
        // ex: _R1, _R2.
        const auto rgroup_number =
            static_cast<unsigned int>(std::stoul(std::string(label.substr(2))));
        auto neighbors = core_mol->atomNeighbors(atom);
        auto* neighbor = *neighbors.begin();
        dummies.push_back({atom->getIdx(), neighbor->getIdx(), rgroup_number});
        dummy_numbers.emplace(atom->getIdx(), rgroup_number);
    }

    std::vector<AttachmentStereo> attachment_stereo;
    std::unordered_set<unsigned int> seen_attach_atoms;
    for (const auto& dummy : dummies) {
        if (!seen_attach_atoms.insert(dummy.attach_idx).second) {
            continue;
        }
        const auto* attach_atom = core_mol->getAtomWithIdx(dummy.attach_idx);
        if (auto stereo = captureAttachmentStereo(*core_mol, *attach_atom,
                                                  dummy_numbers)) {
            attachment_stereo.push_back(std::move(*stereo));
        }
    }

    std::vector<unsigned int> dummy_indices;
    dummy_indices.reserve(dummies.size());
    core_mol->beginBatchEdit();
    for (const auto& dummy : dummies) {
        dummy_indices.push_back(dummy.idx);
        core_mol->removeAtom(dummy.idx);
    }
    core_mol->commitBatchEdit();
    if (core_mol->getNumAtoms() == 0) {
        return std::nullopt;
    }
    std::sort(dummy_indices.begin(), dummy_indices.end());
    std::unordered_map<unsigned int, unsigned int> attach_points;
    for (const auto& dummy : dummies) {
        attach_points[dummy.number] =
            indexAfterRemoval(dummy.attach_idx, dummy_indices);
    }
    for (auto& stereo : attachment_stereo) {
        reindexAttachmentStereo(stereo, dummy_indices);
    }
    core_mol->updatePropertyCache(false);
    RDKit::MolOps::setAromaticity(*core_mol);
    return CoreQuery{std::move(core_mol), std::move(attach_points),
                     std::move(attachment_stereo)};
}

std::optional<std::vector<RGroupQuery>>
parseRGroupQueries(const std::string& rgroups_json)
{
    std::vector<RGroupQuery> rgroups;
    boost::json::value parsed;
    try {
        parsed = boost::json::parse(rgroups_json);
    } catch (const boost::system::system_error&) {
        return std::nullopt;
    }
    if (!parsed.is_object()) {
        return std::nullopt;
    }
    for (const auto& [name, value] : parsed.as_object()) {
        // RGROUPs keys contain the number as element 2
        // ex. R1, R2.
        const auto rgroup_number =
            static_cast<unsigned int>(std::stoul(std::string(name.substr(1))));
        std::unique_ptr<RDKit::RWMol> group_mol(
            RDKit::SmilesToMol(value.as_string().c_str(), 0, false));
        if (!group_mol) {
            return std::nullopt;
        }
        group_mol->updatePropertyCache(false);
        removeHs(*group_mol);

        // RGROUP should only have 1 dummy atom,
        // this check should go into MonomerInfo::validate()
        RDKit::Atom* dummy = nullptr;
        for (auto* atom : group_mol->atoms()) {
            if (atom->getAtomicNum() == 0) {
                if (dummy) {
                    return std::nullopt;
                }
                dummy = atom;
            }
        }
        // No dummy atom found or multiple neighbors
        // this check should go into MonomerInfo::validate()
        if (!dummy || dummy->getDegree() != 1) {
            return std::nullopt;
        }
        auto neighbors = group_mol->atomNeighbors(dummy);
        auto* anchor = *neighbors.begin();
        const auto dummy_idx = dummy->getIdx();
        const std::unordered_map<unsigned int, unsigned int> dummy_numbers{
            {dummy_idx, rgroup_number}};
        auto anchor_stereo =
            captureAttachmentStereo(*group_mol, *anchor, dummy_numbers);
        group_mol->removeAtom(dummy_idx);
        if (anchor_stereo) {
            reindexAttachmentStereo(*anchor_stereo, {dummy_idx});
        }
        group_mol->updatePropertyCache(false);
        RDKit::MolOps::setAromaticity(*group_mol);
        const auto anchor_idx = static_cast<int>(anchor->getIdx());
        rgroups.push_back({rgroup_number, std::move(group_mol), anchor_idx,
                           std::move(anchor_stereo)});
    }
    return std::make_optional(std::move(rgroups));
}

void removePlainHydrogenRGroups(std::vector<RGroupQuery>& rgroups)
{
    std::erase_if(rgroups, [](const RGroupQuery& group) {
        if (group.mol->getNumAtoms() != 1) {
            return false;
        }
        const auto* atom = group.mol->getAtomWithIdx(0);
        return atom->getAtomicNum() == 1 && atom->getIsotope() == 0 &&
               atom->getFormalCharge() == 0;
    });
}

std::unique_ptr<RDKit::RWMol>
makeCoreRGroupVariant(const CoreQuery& core,
                      const std::vector<RGroupQuery>& rgroups, size_t mask,
                      bool require_complete_stereo)
{
    auto variant = std::make_unique<RDKit::RWMol>(*core.mol);
    std::unordered_map<unsigned int, unsigned int> group_anchor_indices;
    std::vector<std::optional<unsigned int>> group_offsets(rgroups.size());
    for (size_t group_idx = 0; group_idx < rgroups.size(); ++group_idx) {
        if ((mask & (size_t{1} << group_idx)) == 0) {
            continue;
        }
        const auto& group = rgroups[group_idx];
        if (group.mol->getNumAtoms() == 0) {
            continue;
        }
        const auto first_group_atom = variant->getNumAtoms();
        variant->insertMol(*group.mol);
        const auto anchor_idx =
            first_group_atom + static_cast<unsigned int>(group.anchor_idx);
        variant->addBond(core.attach_points.at(group.number), anchor_idx,
                         RDKit::Bond::SINGLE);
        group_anchor_indices.emplace(group.number, anchor_idx);
        group_offsets[group_idx] = first_group_atom;
    }

    // RDKit interprets a chiral tag relative to bond order. Replacing a
    // dummy's bond at the end of that order can invert its stereochemistry.
    for (const auto& stereo : core.attachment_stereo) {
        const bool complete = std::all_of(
            stereo.neighbors.begin(), stereo.neighbors.end(),
            [&](const StereoNeighbor& neighbor) {
                return !neighbor.is_rgroup ||
                       group_anchor_indices.contains(neighbor.index);
            });
        if (!complete) {
            // The achiral cache and PDB lookup can still use this variant.
            // A SMARTS lookup cannot infer stereo across a cut bond.
            if (require_complete_stereo) {
                return nullptr;
            }
            variant->getAtomWithIdx(stereo.atom_idx)
                ->setChiralTag(RDKit::Atom::CHI_UNSPECIFIED);
            continue;
        }
        const auto resolve_neighbor =
            [&](const StereoNeighbor& neighbor) -> std::optional<unsigned int> {
            if (!neighbor.is_rgroup) {
                return neighbor.index;
            }
            if (auto it = group_anchor_indices.find(neighbor.index);
                it != group_anchor_indices.end()) {
                return it->second;
            }
            return std::nullopt;
        };
        if (!restoreAttachmentStereo(*variant, stereo.atom_idx, stereo,
                                     resolve_neighbor)) {
            return nullptr;
        }
    }
    for (size_t group_idx = 0; group_idx < rgroups.size(); ++group_idx) {
        if (!group_offsets[group_idx] || !rgroups[group_idx].anchor_stereo) {
            continue;
        }
        const auto& group = rgroups[group_idx];
        const auto offset = *group_offsets[group_idx];
        const auto resolve_neighbor =
            [&](const StereoNeighbor& neighbor) -> std::optional<unsigned int> {
            if (neighbor.is_rgroup) {
                return core.attach_points.at(group.number);
            }
            return offset + neighbor.index;
        };
        if (!restoreAttachmentStereo(*variant,
                                     offset + group.anchor_stereo->atom_idx,
                                     *group.anchor_stereo, resolve_neighbor)) {
            return nullptr;
        }
    }
    return variant;
}

std::optional<std::string> coreRGroupLookupKey(const RDKit::ROMol& mol)
{
    try {
        RDKit::RWMol key_mol(mol);
        // Use an achiral key to include definitions with unspecified stereo.
        // The final core/R-group match checks any stereo they do specify.
        RDKit::MolOps::removeStereochemistry(key_mol);
        key_mol.beginBatchEdit();
        for (auto* atom : key_mol.atoms()) {
            if (atom->getAtomicNum() == 1) {
                key_mol.removeAtom(atom);
            }
        }
        key_mol.commitBatchEdit();
        key_mol.updatePropertyCache(false);
        RDKit::MolOps::setAromaticity(key_mol);
        for (auto* atom : key_mol.atoms()) {
            // R-number maps locate core attachment atoms; they are not
            // compared with labels on the monomer fragment.
            atom->clearProp(RDKit::common_properties::molAtomMapNumber);
            atom->setNumExplicitHs(0);
            atom->setNoImplicit(true);
            atom->setNumRadicalElectrons(0);
        }
        key_mol.updatePropertyCache(false);
        return RDKit::MolToSmiles(key_mol, false);
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

const MonomerDatabase::enumerated_core_rgroup_smiles_map_t&
MonomerDatabase::getEnumeratedCoreRGroupSmiles() const
{
    if (m_core_rgroup_smiles_cache) {
        return *m_core_rgroup_smiles_cache;
    }

    enumerated_core_rgroup_smiles_map_t monomers_by_smiles;
    for (const auto& info :
         getActiveMonomersByPolymerType(ChainType::PEPTIDE)) {
        if (!info.core_smiles || info.core_smiles->empty() || !info.rgroups ||
            info.rgroups->empty() || *info.rgroups == "\"\"") {
            continue;
        }
        const MonomerID id{*info.symbol, ChainType::PEPTIDE};
        try {
            auto core = parseCoreQuery(*info.core_smiles);
            auto rgroups = parseRGroupQueries(*info.rgroups);
            if (!core || !rgroups) {
                continue;
            }
            // Plain hydrogen rgroups like R1 are unnecessary for matching
            removePlainHydrogenRGroups(*rgroups);
            // Avoid exponential index growth for unusually many R-groups.
            // This is very unlikely.
            if (rgroups->size() > 10) {
                continue;
            }

            const size_t variant_count = size_t{1} << rgroups->size();
            for (size_t mask = 0; mask < variant_count; ++mask) {
                auto variant = makeCoreRGroupVariant(*core, *rgroups, mask);
                if (!variant) {
                    continue;
                }
                auto key = coreRGroupLookupKey(*variant);
                if (!key) {
                    continue;
                }
                auto& entries = monomers_by_smiles[*key];
                if (std::find(entries.begin(), entries.end(), id) ==
                    entries.end()) {
                    entries.push_back(id);
                }
            }
        } catch (const std::exception&) {
            continue;
        }
    }
    m_core_rgroup_smiles_cache = std::move(monomers_by_smiles);
    return *m_core_rgroup_smiles_cache;
}

const MonomerDatabase::enumerated_core_smiles_map_t&
MonomerDatabase::getEnumeratedCoreSmiles() const
{
    if (!m_enumerated_core_smiles_cache.has_value()) {
        schrodinger::rdkit_extensions::CaptureRDErrorLog rdkit_log;
        enumerated_core_smiles_map_t core_smiles_to_monomer;

        for (const auto& [smiles, monomer_id] : getAllSMILES()) {
            for (auto&& enumerated_smiles : enumerate_smiles(smiles)) {
                // Note: If there are duplicates, the later entry will
                // overwrite the previous one.
                core_smiles_to_monomer[enumerated_smiles] = monomer_id;
            }
        }

        m_enumerated_core_smiles_cache = std::move(core_smiles_to_monomer);
    }

    return *m_enumerated_core_smiles_cache;
}

/// Given the atomistic representation of a monomer, as well as its SMILES
/// representation, create a query molecule suitable for searching for the
/// monomer in a polymer. This entails deleting some of the attachment points
/// or using wildcards for them, and adding explicit hydrogens to prevent
/// matching bigger structures that have further substituents in non-designated
/// attachment points.
boost::shared_ptr<RDKit::RWMol> make_query(const RDKit::ROMol& mol,
                                           const std::string& smiles)
{
    auto rwmol = boost::shared_ptr<RDKit::RWMol>(RDKit::SmartsToMol(smiles));

    // Helper function to get the first neighbor of an atom
    auto get_neighbor = [&rwmol](RDKit::Atom* atom) -> RDKit::Atom* {
        for (const auto nbr : rwmol->atomNeighbors(atom)) {
            return nbr;
        }
        return nullptr;
    };

    // Create a query for oxygen or nitrogen atoms
    static auto o_n_query_mol =
        std::unique_ptr<RDKit::ROMol>(RDKit::SmartsToMol("*"));
    auto o_n_query = o_n_query_mol->getAtomWithIdx(0);

    rwmol->beginBatchEdit();
    for (auto atom : rwmol->atoms()) {
        auto idx = atom->getIdx();
        auto map_num = atom->getAtomMapNum();
        if (map_num == 2) {
            // In the conventions used by to_monomeric.cpp, the atom originally
            // labeled 2 is the terminal atom, which we label as 9. The 2 gets
            // reassigned to its neighbor.
            auto query_atom = static_cast<RDKit::QueryAtom*>(atom);
            query_atom->setQuery(
                static_cast<RDKit::QueryAtom*>(o_n_query)->getQuery()->copy());
            atom->setAtomMapNum(9);
            auto neighbor = get_neighbor(atom);
            if (neighbor) {
                neighbor->setAtomMapNum(2);
            }
        } else if (map_num == 1 || map_num == 3) {
            // Attachment points 1 and 3 simply get deleted, because they graph
            // are hydrogens that get replaced in the polymer, or are implicit
            // in the free monomer.
            auto neighbor = get_neighbor(atom);
            if (neighbor) {
                neighbor->setAtomMapNum(map_num);
            }
            rwmol->removeAtom(idx);
        }
    }

    /// Add hydrogen queries to non-mapped atoms to prevent unwanted matches.
    for (auto atom : rwmol->atoms()) {
        if (atom->getAtomMapNum() != 0) {
            continue;
        }
        auto idx = atom->getIdx();
        auto num_h = mol.getAtomWithIdx(idx)->getTotalNumHs();
        auto query_atom = static_cast<RDKit::QueryAtom*>(atom);
        query_atom->expandQuery(RDKit::makeAtomHCountQuery(num_h));
    }

    rwmol->commitBatchEdit();

    return rwmol;
}

[[nodiscard]] const std::vector<ResidueQuery>&
MonomerDatabase::getComplexMonomerQueries() const
{
    using namespace RDKit::v2::SmilesParse;
    static auto residue_query = MolFromSmarts("N[C;H,H2]C(=O)[O,N]");
    // A cysteine with a heavy atom on the sulfur (other than the R3 dummy).
    static auto s_substituted_cysteine_query =
        MolFromSmarts("N[CX4H]([CX4H2][SX2][!#0;!#1])C=O");

    // Return the atom indices for the R1 and R2 attachment points (either
    // one may be missing).
    auto find_attchpts = [](auto& mol) {
        std::optional<unsigned int> r1;
        std::optional<unsigned int> r2;
        std::optional<unsigned int> r3;
        for (auto atom : mol.atoms()) {
            switch (atom->getAtomMapNum()) {
                case 1:
                    r1 = atom->getIdx();
                    break;
                case 2:
                    r2 = atom->getIdx();
                    break;
                case 3:
                    r3 = atom->getIdx();
                    break;
            }
        }
        return std::make_tuple(r1, r2, r3);
    };

    // Roughly: a monomer is complex unless it matches the residue_query
    // pattern once and has r1 and r2 four bonds apart, or is tiny.
    auto is_complex = [&](auto& mol) {
        // toMonomeric() partitions structures using a generic cysteine query
        // that would claim the sulfur and leave its substituent behind as a
        // separate monomer, so these need to be matched as a whole.
        if (!SubstructMatch(mol, *s_substituted_cysteine_query).empty()) {
            return true;
        }
        auto matches = SubstructMatch(mol, *residue_query);
        if (matches.size() == 1) {
            // Look at distance between mapping numbers
            auto [r1, r2, r3] = find_attchpts(mol);
            if (r3) {
                auto ca_idx = matches[0][1].second;
                auto n_idx = matches[0][0].second;
                std::list<int> path =
                    RDKit::MolOps::getShortestPath(mol, *r3, ca_idx);
                if (std::ranges::find(path, n_idx) != path.end()) {
                    // The sidechain is on the nitrogen, which isn't handled
                    // by our generic sidechain handling functions.
                    return true;
                }
            }
            if (r1 && r2) {
                auto* dmat = RDKit::MolOps::getDistanceMat(mol);
                auto d = dmat[*r1 * mol.getNumAtoms() + *r2];
                // 4 is the number of bonds between attachment points in a
                // standard aminoacid, i.e. [H:1]-N-C-C(-[O:2])=O
                return d != 4;
            }
            return false;
        } else {
            // This is to to prevent treating things like [am] as complex.
            return mol.getNumAtoms() > 4;
        }
    };

    if (!m_complex_monomer_queries.has_value()) {
        auto queries = std::vector<ResidueQuery>();
        RDKit::MatchVectType res;
        for (const auto& [smiles, monomer_id] : getAllSMILES()) {
            constexpr int debug = 0;
            constexpr bool sanitize = false;
            std::unique_ptr<RDKit::RWMol> mol(
                RDKit::SmilesToMol(smiles, debug, sanitize));
            RDKit::MolOps::sanitizeMol(*mol);
            if (is_complex(*mol)) {
                for (auto q = enumerate_tautomers(smiles); !q.empty();
                     q.pop()) {
                    auto& tautomer = *q.front();
                    auto query = ResidueQuery{};
                    auto can_smiles = RDKit::MolToSmiles(tautomer);
                    std::unique_ptr<RDKit::RWMol> can_tautomer(
                        RDKit::SmilesToMol(can_smiles, debug, sanitize));
                    try {
                        RDKit::MolOps::sanitizeMol(*can_tautomer);
                    } catch (const RDKit::MolSanitizeException&) {
                        // Sometimes the tautomerization reactions produce
                        // an invalid structure; skip it.
                        continue;
                    }
                    query.mol = make_query(*can_tautomer, can_smiles);
                    query.attch_map = make_attch_map(*query.mol);
                    query.name = monomer_id.symbol;
                    query.use_chirality = true;
                    queries.push_back(query);
                }
            }
        }

        // Sort by descending number of atoms so that toMonomeric() will give
        // precedence to the larger complex monomer in cases where one complex
        // monomer is a substructure of another.
        std::ranges::sort(queries, {}, [](auto& q) {
            return -static_cast<int>(q.mol->getNumAtoms());
        });

        m_complex_monomer_queries = std::move(queries);
    }
    return *m_complex_monomer_queries;
}

void MonomerDatabase::onDatabaseChanged()
{
    m_monomer_info_cache->clear();
    m_enumerated_core_smiles_cache.reset();
    m_monomer_smiles_signature_cache.clear();
    m_core_rgroup_smiles_cache.reset();
    m_complex_monomer_queries.reset();
    m_database_changed();
}

/**
 * @return the given monomers grouped by their natural analog, in their
 * original order. Monomers without a natural analog are skipped.
 */
static std::unordered_map<std::string, std::vector<MonomerInfo>>
group_by_natural_analog(std::vector<MonomerInfo> monomers)
{
    std::unordered_map<std::string, std::vector<MonomerInfo>> result;
    for (auto& monomer : monomers) {
        if (monomer.natural_analog) {
            result[*monomer.natural_analog].push_back(std::move(monomer));
        }
    }
    return result;
}

[[nodiscard]] std::unordered_map<std::string, std::vector<MonomerInfo>>
MonomerDatabase::getMonomersByNaturalAnalog(ChainType polymer_type) const
{
    return group_by_natural_analog(getMonomers(
        {m_core_monomers_db, m_custom_monomers_db}, polymer_type, true));
}

std::unordered_map<std::string, std::vector<MonomerInfo>>
MonomerDatabase::getCoreMonomersByNaturalAnalog(ChainType polymer_type) const
{
    return group_by_natural_analog(
        getMonomers({m_core_monomers_db}, polymer_type, true));
}

std::vector<MonomerInfo>
MonomerDatabase::getMonomersByPolymerType(ChainType polymer_type) const
{
    return getMonomers({m_core_monomers_db, m_custom_monomers_db}, polymer_type,
                       false);
}

std::vector<MonomerInfo>
MonomerDatabase::getActiveMonomersByPolymerType(ChainType polymer_type) const
{
    std::vector<MonomerInfo> active_monomers;
    std::unordered_map<std::string, size_t> positions;
    // getMonomersByPolymerType() lists custom monomers after core monomers, so
    // a later monomer with the same symbol overrides an earlier one
    for (auto& monomer : getMonomersByPolymerType(polymer_type)) {
        if (!monomer.symbol) {
            continue;
        }
        auto [it, inserted] =
            positions.try_emplace(*monomer.symbol, active_monomers.size());
        if (inserted) {
            active_monomers.push_back(std::move(monomer));
        } else {
            active_monomers[it->second] = std::move(monomer);
        }
    }
    return active_monomers;
}

std::vector<MonomerInfo> MonomerDatabase::getCustomMonomers() const
{
    return getMonomers({m_custom_monomers_db}, std::nullopt, false);
}

std::vector<MonomerInfo> MonomerDatabase::getCoreMonomers() const
{
    return getMonomers({m_core_monomers_db}, std::nullopt, false);
}

std::vector<MonomerInfo>
MonomerDatabase::getMonomers(std::initializer_list<sqlite3*> dbs,
                             std::optional<ChainType> polymer_type,
                             bool non_natural_only) const
{
    std::vector<std::string> conditions;
    if (polymer_type.has_value()) {
        conditions.push_back(fmt::format("{}=?", polymer_type_column));
    }
    if (non_natural_only) {
        conditions.push_back(
            fmt::format("{} != {}", symbol_column, analog_column));
    }
    auto where_clause =
        conditions.empty()
            ? std::string()
            : fmt::format(" WHERE {}", fmt::join(conditions, " AND "));
    auto sql =
        fmt::format("SELECT {} FROM {}{};", fmt::join(getDbFields(), ", "),
                    monomer_defs_table, where_clause);
    auto type_value =
        polymer_type.has_value() ? toString(*polymer_type) : std::string();

    std::vector<MonomerInfo> result;

    sqlite3_stmt* stmt = nullptr;
    for (sqlite3* db : dbs) {
        if (db == nullptr ||
            sqlite3_prepare_v2(db, sql.c_str(), -1, &stmt, NULL) != SQLITE_OK) {
            continue;
        }
        managed_stmt_t statement(stmt, &sqlite3_finalize);
        if (polymer_type.has_value()) {
            sqlite3_bind_text(stmt, 1, type_value.c_str(), -1,
                              SQLITE_TRANSIENT);
        }

        for (auto rc = sqlite3_step(stmt); rc == SQLITE_ROW;
             rc = sqlite3_step(stmt)) {
            result.push_back(read_monomer_info_row(stmt));
        }
    }

    return result;
}

} // namespace rdkit_extensions
} // namespace schrodinger
