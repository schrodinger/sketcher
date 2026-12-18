#pragma once

#include <initializer_list>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "schrodinger/rdkit_extensions/definitions.h"

#include <boost/noncopyable.hpp>
#include <boost/filesystem/path.hpp>
#include <boost/shared_ptr.hpp>
#include <boost/signals2/signal.hpp>

struct sqlite3;

inline constexpr std::string_view CUSTOM_MONOMER_DB_PATH_ENV_VAR =
    "SCHRODINGER_CUSTOM_MONOMER_DB_PATH";

namespace RDKit
{
class RWMol;
}

namespace schrodinger
{
namespace rdkit_extensions
{
enum class ChainType;
template <class KeyType, class ValueType> class LruCache;

/**
 * Whether the symbol represents an unknown HELM amino acid or base.
 */
RDKIT_EXTENSIONS_API bool is_unknown_monomer(std::string_view symbol,
                                             ChainType chain_type);

using opt_string_t = std::optional<std::string>;

// Returns path of custom monomer database if it exists, otherwise returns
RDKIT_EXTENSIONS_API std::optional<std::string> getMonomerDbPath();

struct RDKIT_EXTENSIONS_API MonomerInfo {
    opt_string_t symbol = std::nullopt;
    opt_string_t polymer_type = std::nullopt;
    opt_string_t natural_analog = std::nullopt;
    opt_string_t smiles = std::nullopt;
    opt_string_t core_smiles = std::nullopt;
    opt_string_t name = std::nullopt;
    opt_string_t monomer_type = std::nullopt;
    opt_string_t author = std::nullopt;
    opt_string_t pdbcode = std::nullopt;
    opt_string_t rgroups = std::nullopt;

    size_t getHash() const;
    bool areRequiredFieldsPopulated() const;
};

struct RDKIT_EXTENSIONS_API ResidueQuery {
    /// Query molecule
    boost::shared_ptr<RDKit::RWMol> mol;

    /// Map from atom index to attachment point number
    std::vector<unsigned int> attch_map;

    /// Query name used for logging
    std::string name;

    /// Whether to consider chirality while doing the substructure search.
    /// Usually false for generic queries but true for specific monomers.
    bool use_chirality;

    /// Getter for calling from Python.
    // (I gave up on trying to get SWIG to convert the type of mol correctly
    // when accessing the member variable directly.)
    boost::shared_ptr<RDKit::RWMol> getMol() const
    {
        return mol;
    }
};

/// A custom monomer is uniquely identified by it chain type (PEPTIDE, RNA,
/// CHEM...) and symbol. For example, there can be both a PEPTIDE "A" (alanine)
/// and an RNA "A" (adenine).
struct RDKIT_EXTENSIONS_API MonomerID {
    std::string symbol;
    ChainType chain_type;

    bool operator==(const MonomerID&) const = default;
};

class RDKIT_EXTENSIONS_API MonomerDatabase : public boost::noncopyable
{
  public:
    // (HELM symbol, smiles, chain type)
    using helm_info_t =
        std::optional<std::tuple<std::string, std::string, ChainType>>;
    using monomer_smiles_t = std::pair<std::string, MonomerID>;
    using all_smiles_t = std::vector<monomer_smiles_t>;
    using enumerated_core_smiles_map_t =
        std::unordered_map<std::string, MonomerID>;
    using enumerated_core_rgroup_smiles_map_t =
        std::unordered_map<std::string, std::vector<MonomerID>>;

    // Get the current DB instance. It will always contain an
    // up-to-date table with our core monomer, and MAY contain
    // an additional table with custom definitions.
    [[nodiscard]] static MonomerDatabase& instance();

    ~MonomerDatabase();

    // Subscribe to completed database updates. Keep the returned connection
    // alive to receive notifications; destroying it unsubscribes. Callbacks
    // run synchronously after cache invalidation and must not throw or mutate
    // the database. Notifications may also be sent for no-op updates.
    [[nodiscard]] boost::signals2::scoped_connection subscribeToChanges(
        const boost::signals2::signal<void()>::slot_type& callback);

    // Peptide X and RNA N are reserved for unknown residues. JSON imports
    // report these definitions as failed rows. SQL and SQLite imports reject
    // the database with a runtime_error if either definition is present.

    // Populate the custom monomers table with the given SQL.
    // Note that any prior custom definitions will be dropped
    // if the SQL is successful (on failure, previous contents
    // will be preserved).
    // Also, be careful with this one, as the SQL may drop/alter
    // the table schema, which may result in a DB missing some
    // required columns!
    // @throws std::runtime_error if the SQL fails to execute,
    //    or the resulting table is missing some required columns.
    void loadMonomersFromSql(std::string_view sql);

    /**
     * Populate the custom monomers table with definitions parsed from JSON.
     * Any prior custom definitions will be dropped if the import succeeds and
     * preserved if an exception is thrown during the import process.
     * @param json JSON string containing the new monomer definitions.
     * @param run_smiles_canonicalization Run SMILES canonicalization for the
     * new database contents and ensure that the core SMILES field is populated
     * for all monomers. Defaults to true. Set this to false to skip
     * canonicalization only when all SMILES in the JSON string have been
     * canonicalized using the same canonicalization scheme as the Sketcher, and
     * all monomers have a core SMILES specified.
     * @return A pair of vectors of strings containing the logs for successful
     * and failed insertions.
     * @throw std::runtime_error if the JSON fails to parse or due to DB related
     * problems.
     */
    std::pair<std::vector<std::string>, std::vector<std::string>>
    loadMonomersFromJson(std::string_view json,
                         bool run_smiles_canonicalization = true);

    // use the indicated SQLite DB file as the source for custom
    // monomer definitions.
    // @throws std::runtime_error if the DB file cannot be opened,
    //    the 'monomers' table is missing, or some required columns
    //    do not exist in the DB file.
    void loadMonomersFromSQLiteFile(boost::filesystem::path db_file);

    // Insert the custom monomers in JSON format into the custom
    // definitions table. Definitions conflicting on symbol/polymer type,
    // name, or SMILES are replaced; other definitions are preserved.
    // @returns a pair of vectors of strings containing the logs for
    //    successful and failed insertions.
    // @throws std::runtime_error if the JSON fails to parse or due to
    //    DB related problems.
    std::pair<std::vector<std::string>, std::vector<std::string>>
    insertMonomersFromJson(std::string_view json);

    void resetMonomerDefinitions();

    [[nodiscard]] std::vector<std::string> getDbFields() const;

    [[nodiscard]] MonomerInfo getMonomerInfo(const std::string& monomer_id,
                                             ChainType polymer_type) const;

    [[nodiscard]] MonomerInfo
    getMonomerInfoBySmiles(const std::string& smiles) const;

    [[nodiscard]] opt_string_t getMonomerSmiles(const std::string& monomer_id,
                                                ChainType polymer_type) const;

    // Find a registered monomer with the same structure and attachment-point
    // layout as an inline SMILES monomer of the specified polymer type.
    // Ignore formatting and cosmetic CXSMILES metadata, retaining stereo.
    // Compare explicit leaving groups only when both structures specify them,
    // ignoring their protonation state. A custom definition that overrides a
    // core monomer replaces the core definition for that symbol. When
    // multiple monomers match, prefer, in order:
    //  1. standard monomers, i.e. monomers that are their own natural analog
    //  2. monomers whose symbol is in the core database (including custom
    //     overrides of core monomers) over monomers only in the custom database
    //  3. the lexically first HELM symbol
    // Returns nullopt for invalid, unmatched, or ambiguous attachment labels.
    [[nodiscard]] std::optional<MonomerID>
    findMonomerBySmiles(const std::string& smiles,
                        ChainType polymer_type) const;

    // Find every registered monomer that findMonomerBySmiles considers a match
    // for the given inline SMILES monomer, in order of preference (i.e. the
    // first element, if any, is the monomer that findMonomerBySmiles returns).
    // Returns an empty vector for invalid or unmatched SMILES.
    [[nodiscard]] std::vector<MonomerID>
    findAllMonomersBySmiles(const std::string& smiles,
                            ChainType polymer_type) const;

    [[nodiscard]] opt_string_t getNaturalAnalog(const std::string& monomer_id,
                                                ChainType polymer_type) const;

    [[nodiscard]] opt_string_t getPdbCode(const std::string& monomer_id,
                                          ChainType polymer_type) const;

    [[nodiscard]] helm_info_t
    getHelmInfo(const std::string& three_letter_code) const;

    // Return all information stored in the currently active DBs.
    // Note that definitions may be duplicated between the "core"
    // and the "custom" DBs.
    // @param include_core : whether to include the core monomers
    //   in the output or just return the custom ones. Default: true.
    // @returns a JSON string with the content of the DBs.
    [[nodiscard]] std::string
    getMonomerDefinitions(bool include_core = true) const;

    // Canonicalize SMILES fields in the DBs, deriving CORE_SMILES from SMILES
    // only when CORE_SMILES was not supplied.
    // This should be used after loading SQL/JSON/a SQLite file.
    void canonicalizeSmilesFields(bool include_core = false);

    [[nodiscard]] all_smiles_t getAllSMILES() const;

    // Return a cached map from enumerated core SMILES to monomer symbol and
    // chain type.
    // The cache is invalidated whenever the database is modified.
    [[nodiscard]] const enumerated_core_smiles_map_t&
    getEnumeratedCoreSmiles() const;

    /**
     * Return a lookup table for identifying custom peptide monomers from their
     * CORE_SMILES + RGROUPS definitions, used by toMonomeric() when a fragment
     * doesn't match any monomer's SMILES exactly.
     *
     * For each peptide monomer that defines both CORE_SMILES and RGROUPS (in
     * practice, custom monomers; a custom definition overrides a built-in one
     * with the same symbol), every combination of the core with or without each
     * of its leaving groups is built. Each combination is entered under its
     * coreRGroupLookupKey(), a skeleton-only SMILES that ignores
     * stereochemistry and hydrogens. Several monomers can share a key (e.g.
     * stereoisomers), so the values are lists of candidates that callers must
     * confirm with a full match.
     *
     * Hydrogen-only leaving groups are ignored, and monomers with more than 10
     * remaining leaving groups or with unparseable definitions are left out.
     *
     * The table is built on first use and discarded whenever the database is
     * modified.
     */
    [[nodiscard]] const enumerated_core_rgroup_smiles_map_t&
    getEnumeratedCoreRGroupSmiles() const;

    // Returns non-natural monomers grouped by their natural analog symbol.
    // Only returns monomers where SYMBOL != NATURAL_ANALOG.
    [[nodiscard]] std::unordered_map<std::string, std::vector<MonomerInfo>>
    getMonomersByNaturalAnalog(ChainType polymer_type) const;

    // Like getMonomersByNaturalAnalog(), but only reads the core DB, so the
    // result doesn't depend on any custom DB, including custom monomers that
    // override core monomers.
    [[nodiscard]] std::unordered_map<std::string, std::vector<MonomerInfo>>
    getCoreMonomersByNaturalAnalog(ChainType polymer_type) const;

    // Returns all monomers of the given polymer type, including monomers
    // without a natural analog.
    [[nodiscard]] std::vector<MonomerInfo>
    getMonomersByPolymerType(ChainType polymer_type) const;

    // Returns every monomer in the custom DB, of all polymer types, or an
    // empty vector if no custom DB is loaded. Custom monomers that override
    // core monomers are included.
    [[nodiscard]] std::vector<MonomerInfo> getCustomMonomers() const;

    // Returns every monomer in the core DB, of all polymer types, including
    // core monomers that are overridden by a custom monomer.
    [[nodiscard]] std::vector<MonomerInfo> getCoreMonomers() const;

    // Return the cached list of complex monomer queries. (A "complex
    // monomer" is one that can't be matched correctly using a generic SMARTS
    // pattern.) The cache is invalidated whenever the database is modified.
    [[nodiscard]] const std::vector<ResidueQuery>&
    getComplexMonomerQueries() const;

  private:
    // A monomer from the database paired with its SMILES signature. Defined in
    // monomer_database.cpp so that the signature type stays private to that
    // file.
    struct monomer_smiles_candidate_t;

    // Visit matching definitions in preference order until visit returns false.
    template <typename Visitor>
    void visitMonomersBySmiles(const std::string& smiles,
                               ChainType polymer_type, Visitor visit) const;

    // Read the monomers from each of the given DBs, in order, skipping any
    // null DB handles.
    // @param dbs : the DB handles to read from.
    // @param polymer_type : if given, only read monomers of this type.
    // @param non_natural_only : whether to only read monomers where
    //   SYMBOL != NATURAL_ANALOG.
    std::vector<MonomerInfo> getMonomers(std::initializer_list<sqlite3*> dbs,
                                         std::optional<ChainType> polymer_type,
                                         bool non_natural_only) const;

    // Returns the monomers of the given polymer type that are in effect: each
    // symbol appears once, as its custom definition if one exists and as its
    // core definition otherwise. A custom monomer that overrides a core monomer
    // takes the core monomer's place in the list; other custom monomers follow
    // the core monomers. Monomers without a symbol are omitted.
    std::vector<MonomerInfo>
    getActiveMonomersByPolymerType(ChainType polymer_type) const;

    // this is private because we don't want to allow managing
    // just any db -- we require the proper schema!
    MonomerDatabase();

    // swaps the SQLite DB we use to read the custom monomers
    // from. The instance will take ownership of the DB and close
    // the current DB instance if there's one.
    void swap_custom_monomers_db(sqlite3* db);

    // Return missing schema fields. If the schema is complete, throw
    // std::runtime_error for definitions of reserved HELM symbols.
    [[nodiscard]] std::vector<std::string> check_db(sqlite3* db) const;

    void dumpToFile(sqlite3* db, boost::filesystem::path db_file) const;

    // Invalidate derived data before notifying readers of a completed update.
    void onDatabaseChanged();

    boost::signals2::signal<void()> m_database_changed;

    sqlite3* m_core_monomers_db = nullptr;
    sqlite3* m_custom_monomers_db = nullptr;

    // Results of getMonomerInfo, including symbols that aren't in the
    // database, keyed by chain type and trimmed symbol. Held by pointer so
    // that this header doesn't need to include lru_cache.h.
    std::unique_ptr<LruCache<std::string, MonomerInfo>> m_monomer_info_cache;

    // Cache for enumerated core SMILES to monomer symbol and chain type.
    mutable std::optional<enumerated_core_smiles_map_t>
        m_enumerated_core_smiles_cache;

    // SMILES signatures of the active monomer definitions, used by
    // findMonomerBySmiles. Cached per polymer type and cleared with the other
    // derived data after a database update.
    mutable std::unordered_map<ChainType,
                               std::vector<monomer_smiles_candidate_t>>
        m_monomer_smiles_signature_cache;

    mutable std::optional<enumerated_core_rgroup_smiles_map_t>
        m_core_rgroup_smiles_cache;

    // Cache for complex monomer queries
    mutable std::optional<std::vector<ResidueQuery>> m_complex_monomer_queries;
};
} // namespace rdkit_extensions
} // namespace schrodinger
