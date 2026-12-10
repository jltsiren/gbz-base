//! GBZ-base and GAF-base: SQLite databases storing a GBZ graph and sequence alignments to the graph.

#[cfg(feature = "gaf-base")]
use crate::{Alignment, AlignmentBlock};
use crate::error::{Error, Result};
#[cfg(feature = "gaf-base")]
use crate::formats::{self, JSONValue};
use crate::utils;
#[cfg(feature = "gaf-base")]
use crate::utils::PathStartSource;

#[cfg(feature = "gaf-base")]
use std::io::BufRead;
use std::path::Path;
use std::fs;
#[cfg(feature = "gaf-base")]
use std::sync::{mpsc, Arc};
#[cfg(feature = "gaf-base")]
use std::thread;

use rusqlite::{Connection, OpenFlags, OptionalExtension, Row, Statement};
use rusqlite::types::{ToSql, FromSql};

use gbz::{FullPathName, GBWT, GBZ, GraphName, Orientation, Pos};
#[cfg(feature = "gaf-base")]
use gbz::GBWTBuilder;
use gbz::algorithms;
use gbz::bwt::{BWT, Record};
use gbz::support::{self, Tags, Chains};

use simple_sds::{binaries, serialize};

#[cfg(test)]
mod tests;

//-----------------------------------------------------------------------------

/// A database connection to a GBZ-base database.
///
/// This structure stores a database connection and some header information.
/// In multi-threaded applications, each thread should have its own connection.
/// Graph operations are supported through the [`GraphInterface`] structure.
///
/// # Examples
///
/// ```
/// use gbz_base::GBZBase;
/// use gbz::support;
/// use simple_sds::{binaries, serialize};
/// use std::fs;
///
/// // Create the database.
/// let gbz_file = support::get_test_data("example.gbz");
/// let db_file = serialize::temp_file_name("gbz-base");
/// assert!(!binaries::file_exists(&db_file));
/// // We find top-level chains from the graph instead of providing them in a separate file.
/// let result = GBZBase::create_from_files(&gbz_file, None, &db_file);
/// assert!(result.is_ok());
///
/// // Open the database and check some header information.
/// let database = GBZBase::open(&db_file).unwrap();
/// assert_eq!(database.nodes(), 12);
/// assert_eq!(database.samples(), 2);
/// assert_eq!(database.haplotypes(), 3);
/// assert_eq!(database.contigs(), 2);
/// assert_eq!(database.paths(), 6);
///
/// // Clean up.
/// drop(database);
/// fs::remove_file(&db_file).unwrap();
/// ```
#[derive(Debug)]
pub struct GBZBase {
    connection: Connection,
    version: String,
    nodes: usize,
    chains: usize,
    chain_links: usize,
    paths: usize,
    samples: usize,
    haplotypes: usize,
    contigs: usize,
}

/// Using the database.
impl GBZBase {
    /// Index positions at the start of a node on reference paths approximately every this many base pairs.
    pub const INDEX_INTERVAL: usize = 1000;

    // Key for database version.
    const KEY_VERSION: &'static str = "version";

    /// Current database version.
    pub const VERSION: &'static str = "GBZ-base version 4";

    // Key for node count.
    const KEY_NODES: &'static str = "nodes";

    // Key for chain count.
    const KEY_CHAINS: &'static str = "chains";

    // Key for the total number of links in the chains.
    const KEY_CHAIN_LINKS: &'static str = "chain_links";

    // Key for path count.
    const KEY_PATHS: &'static str = "paths";

    // Key for sample count.
    const KEY_SAMPLES: &'static str = "samples";

    // Key for sample count.
    const KEY_HAPLOTYPES: &'static str = "haplotypes";

    // Key for sample count.
    const KEY_CONTIGS: &'static str = "contigs";

    // Prefix for GBWT tag keys.
    const KEY_GBWT: &'static str = "gbwt_";

    // Prefix for GBZ tag keys.
    const KEY_GBZ: &'static str = "gbz_";

    /// Opens a connection to the database in the given file or SQLite `file:` URI.
    ///
    /// Reads the header information.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::Unsupported`](crate::ErrorKind::Unsupported) error if the database is of an unsupported version.
    /// Returns an [`ErrorKind::InvalidData`](crate::ErrorKind::InvalidData) error if the stored header information is corrupt.
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn open<P: AsRef<Path>>(filename: P) -> Result<Self> {
        let flags = OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX | OpenFlags::SQLITE_OPEN_URI;
        let connection = Connection::open_with_flags(filename, flags)?;
        connection.busy_timeout(std::time::Duration::from_secs(60))?;

        // Get some header information.
        let mut get_tag = connection.prepare(
            "SELECT value FROM Tags WHERE key = ?1"
        )?;
        let version = get_string_value(&mut get_tag, Self::KEY_VERSION)?;
        if version != Self::VERSION {
            return Err(Error::unsupported(format!("Unsupported database version: {} (expected {})", version, Self::VERSION)));
        }
        let nodes = get_numeric_value(&mut get_tag, Self::KEY_NODES)?;
        let chains = get_numeric_value(&mut get_tag, Self::KEY_CHAINS)?;
        let chain_links = get_numeric_value(&mut get_tag, Self::KEY_CHAIN_LINKS)?;
        let paths = get_numeric_value(&mut get_tag, Self::KEY_PATHS)?;
        let samples = get_numeric_value(&mut get_tag, Self::KEY_SAMPLES)?;
        let haplotypes = get_numeric_value(&mut get_tag, Self::KEY_HAPLOTYPES)?;
        let contigs = get_numeric_value(&mut get_tag, Self::KEY_CONTIGS)?;
        drop(get_tag);

        Ok(GBZBase {
            connection,
            version,
            nodes, chains, chain_links,
            paths, samples, haplotypes, contigs,
        })
    }

    /// Returns the filename of the database or an error if there is no filename.
    pub fn filename(&self) -> Option<&str> {
        self.connection.path()
    }

    /// Returns the size of the database file in a human-readable format.
    pub fn file_size(&self) -> Option<String> {
        let filename = self.filename()?;
        utils::file_size(filename)
    }

    /// Returns the version of the database.
    pub fn version(&self) -> &str {
        &self.version
    }

    /// Returns the number of nodes in the graph.
    pub fn nodes(&self) -> usize {
        self.nodes
    }

    /// Returns the number of top-level chains with stored links between boundary nodes.
    pub fn chains(&self) -> usize {
        self.chains
    }

    /// Returns the total number of links in the top-level chains.
    pub fn chain_links(&self) -> usize {
        self.chain_links
    }

    /// Returns the number of paths in the graph.
    pub fn paths(&self) -> usize {
        self.paths
    }

    /// Returns the number of samples in path metadata.
    pub fn samples(&self) -> usize {
        self.samples
    }

    /// Returns the number of haplotypes in path metadata.
    pub fn haplotypes(&self) -> usize {
        self.haplotypes
    }

    /// Returns the number of contigs in path metadata.
    pub fn contigs(&self) -> usize {
        self.contigs
    }

    // TODO: What is the actual interface we want to support?
    /// Executes custom SQLite `PRAGMA` statements on the underlying connection.
    ///
    /// See also [`set_pragma`](Self::set_pragma).
    ///
    /// # Arguments
    ///
    /// * `sql`: One or more semicolon-separated SQLite statements (e.g., `"PRAGMA mmap_size = 67108864;"`).
    ///
    /// # Errors
    ///
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn execute_pragma(&self, sql: &str) -> Result<()> {
        self.connection.execute_batch(sql).map_err(Error::from)
    }

    /// Executes `PRAGMA name = value` on the underlying connection.
    ///
    /// Returns the value that was actually set.
    ///
    /// # Arguments
    ///
    /// * `name`: The name of the SQLite pragma.
    /// * `value`: The value to set for the pragma.
    ///
    /// # Errors
    ///
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn set_pragma<V: ToSql + FromSql>(&self, name: &str, value: V) -> Result<V> {
        let result = self.connection.pragma_update_and_check(
            None, name, &value,
            |result| result.get::<_, V>(0)
        );
        match result {
            Ok(value) => Ok(value),
            Err(rusqlite::Error::QueryReturnedNoRows) => {
                self.connection.pragma_query_value(
                    None, name,
                    |row| row.get::<_, V>(0)
                ).map_err(Error::from)
            },
            Err(err) => Err(Error::from(err)),
        }
    }

    // Returns a prepared statement using the underlying connection.
    pub(crate) fn prepare<'a>(&'a self, sql: &str) -> Result<Statement<'a>> {
        self.connection.prepare(sql).map_err(Error::from)
    }
}

//-----------------------------------------------------------------------------

/// Creating the database.
impl GBZBase {
    /// Creates a new database from the input files.
    ///
    /// # Arguments
    ///
    /// * `gbz_file`: Name of the file containing the GBZ graph.
    /// * `chains_file`: Name of the file containing top-level chains.
    ///   If not provided, this tries to find the chains using [`algorithms::find_chains`] that works with Minigraph–Cactus graphs.
    ///   Use [`Self::create`] with empty chains to build a database without chains.
    /// * `db_file`: Name of the database file to be created.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::InvalidQuery`](crate::ErrorKind::InvalidQuery) error if the database already exists.
    /// Returns an [`ErrorKind::InvalidData`](crate::ErrorKind::InvalidData) error if the GBZ graph does not contain sufficient metadata.
    /// Passes through any [`ErrorKind::Io`](crate::ErrorKind::Io) and [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn create_from_files(gbz_file: &Path, chains_file: Option<&Path>, db_file: &Path) -> Result<()> {
        eprintln!("Loading GBZ graph {}", gbz_file.display());
        let graph: GBZ = serialize::load_from(gbz_file)?;
        let chains = if let Some(filename) = chains_file {
            eprintln!("Loading top-level chain file {}", filename.display());
            serialize::load_from(filename)?
        } else {
            eprintln!("Finding top-level chains in the graph");
            let chains = algorithms::find_chains(&graph);
            let total_chains = chains.len() + chains.trivial_chains().unwrap_or(0);
            if let Some(components) = chains.components() && total_chains != components {
                eprintln!("Warning: Found top-level chains for {} components out of {}", total_chains, components);
                eprintln!("Warning: Queries using --snarls or --extend-snarls may not work correctly");
            }
            let components = if let Some(components) = chains.components() {
                components.to_string()
            } else {
                String::from("an unknown number of")
            };
            eprintln!("Found {} chains with {} links for {} components", chains.len(), chains.links(), components);
            chains
        };
        Self::create(&graph, &chains, db_file)
    }

    // Sanity checks for the GBZ graph. We do not want to handle graphs without sufficient metadata.
    fn sanity_checks(graph: &GBZ) -> Result<()> {
        let metadata = graph.metadata().ok_or_else(||
            Error::invalid_data("The graph does not contain metadata")
        )?;

        if !metadata.has_path_names() {
            return Err(Error::invalid_data("The metadata does not contain path names"));
        }
        if !metadata.has_sample_names() {
            return Err(Error::invalid_data("The metadata does not contain sample names"));
        }
        if !metadata.has_contig_names() {
            return Err(Error::invalid_data("The metadata does not contain contig names"));
        }

        Ok(())
    }

    /// Creates a new database from the given inputs.
    ///
    /// # Arguments
    ///
    /// * `graph`: GBZ graph.
    /// * `chains`: Top-level chains.
    /// * `filename`: Name of the database file to be created.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::InvalidQuery`](crate::ErrorKind::InvalidQuery) error if the database already exists.
    /// Returns an [`ErrorKind::InvalidData`](crate::ErrorKind::InvalidData) error if the GBZ graph does not contain sufficient metadata.
    /// Passes through any [`ErrorKind::Io`](crate::ErrorKind::Io) and [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn create<P: AsRef<Path>>(graph: &GBZ, chains: &Chains, filename: P) -> Result<()> {
        eprintln!("Creating database {}", filename.as_ref().display());
        if binaries::file_exists(&filename) {
            return Err(Error::invalid_query(format!("Database {} already exists", filename.as_ref().display())));
        }
        Self::sanity_checks(graph)?;

        let mut connection = Connection::open(filename)?;
        Self::insert_tags(graph, chains, &mut connection)?;
        Self::insert_nodes(graph, chains, &mut connection)?;
        Self::insert_paths(graph, &mut connection)?;
        Self::index_reference_paths(graph, &mut connection)?;
        Ok(())
    }

    fn insert_tags(graph: &GBZ, chains: &Chains, connection: &mut Connection) -> rusqlite::Result<()> {
        eprintln!("Inserting header and tags");

        // Create the tags table.
        connection.execute(
            "CREATE TABLE Tags (
                key TEXT PRIMARY KEY,
                value TEXT NOT NULL
            ) STRICT",
            (),
        )?;

        // Insert header and tags.
        let mut inserted = 0;
        let transaction = connection.transaction()?;
        {
            let mut insert = transaction.prepare(
                "INSERT INTO Tags(key, value) VALUES (?1, ?2)"
            )?;

            // Header.
            let metadata = graph.metadata().unwrap();
            insert.execute((Self::KEY_VERSION, Self::VERSION))?;
            insert.execute((Self::KEY_NODES, graph.nodes()))?;
            insert.execute((Self::KEY_CHAINS, chains.len()))?;
            insert.execute((Self::KEY_CHAIN_LINKS, chains.links()))?;
            insert.execute((Self::KEY_PATHS, metadata.paths()))?;
            insert.execute((Self::KEY_SAMPLES, metadata.samples()))?;
            insert.execute((Self::KEY_HAPLOTYPES, metadata.haplotypes()))?;
            insert.execute((Self::KEY_CONTIGS, metadata.contigs()))?;
            inserted += 6;

            // GBWT tags.
            let index: &GBWT = graph.as_ref();
            for (key, value) in index.tags().iter() {
                let key = format!("{}{}", Self::KEY_GBWT, key);
                insert.execute((key, value))?;
                inserted += 1;
            }

            // GBZ tags.
            for (key, value) in graph.tags().iter() {
                let key = format!("{}{}", Self::KEY_GBZ, key);
                insert.execute((key, value))?;
                inserted += 1;
            }
        }
        transaction.commit()?;

        eprintln!("Inserted {} key-value pairs", inserted);
        Ok(())
    }

    fn insert_nodes(graph: &GBZ, chains: &Chains, connection: &mut Connection) -> rusqlite::Result<()> {
        eprintln!("Inserting nodes");

        // Create the nodes table.
        connection.execute(
            "CREATE TABLE Nodes (
                handle INTEGER PRIMARY KEY,
                edges BLOB NOT NULL,
                bwt BLOB NOT NULL,
                sequence BLOB NOT NULL,
                next INTEGER
            ) STRICT",
            (),
        )?;

        // Insert the nodes.
        let mut inserted = 0;
        let transaction = connection.transaction()?;
        {
            let mut insert = transaction.prepare(
                "INSERT INTO Nodes(handle, edges, bwt, sequence, next) VALUES (?1, ?2, ?3, ?4, ?5)"
            )?;
            let index: &GBWT = graph.as_ref();
            let bwt: &BWT = index.as_ref();
            for node_id in graph.node_iter() {
                // Forward orientation.
                let forward_id = support::encode_node(node_id, Orientation::Forward);
                let record_id = index.node_to_record(forward_id);
                let (edge_bytes, bwt_bytes) = bwt.compressed_record(record_id).unwrap();
                let sequence = graph.sequence(node_id).unwrap();
                let encoded_sequence = utils::encode_sequence(sequence);
                let next: Option<usize> = chains.next(forward_id);
                insert.execute((forward_id, edge_bytes, bwt_bytes, encoded_sequence, next))?;
                inserted += 1;
        
                // Reverse orientation.
                let reverse_id = support::encode_node(node_id, Orientation::Reverse);
                let record_id = index.node_to_record(reverse_id);
                let (edge_bytes, bwt_bytes) = bwt.compressed_record(record_id).unwrap();
                let sequence = support::reverse_complement(sequence);
                let encoded_sequence = utils::encode_sequence(&sequence);
                let next: Option<usize> = chains.next(reverse_id);
                insert.execute((reverse_id, edge_bytes, bwt_bytes, encoded_sequence, next))?;
                inserted += 1;
            }
        }
        transaction.commit()?;

        eprintln!("Inserted {} node records", inserted);
        Ok(())
    }

    fn insert_paths(graph: &GBZ, connection: &mut Connection) -> rusqlite::Result<()> {
        eprintln!("Inserting paths");

        // Create the paths table.
        connection.execute(
            "CREATE TABLE Paths (
                handle INTEGER PRIMARY KEY,
                fw_node INTEGER NOT NULL,
                fw_offset INTEGER NOT NULL,
                rev_node INTEGER NOT NULL,
                rev_offset INTEGER NOT NULL,
                sample TEXT NOT NULL,
                contig TEXT NOT NULL,
                haplotype INTEGER NOT NULL,
                fragment INTEGER NOT NULL,
                is_indexed INTEGER NOT NULL
            ) STRICT",
            (),
        )?;

        // Insert path starts and metadata.
        let mut inserted = 0;
        let transaction = connection.transaction()?;
        {
            let mut insert = transaction.prepare(
                "INSERT INTO
                    Paths(handle, fw_node, fw_offset, rev_node, rev_offset, sample, contig, haplotype, fragment, is_indexed)
                    VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, FALSE)"
            )?;
            let index: &GBWT = graph.as_ref();
            let metadata = graph.metadata().unwrap();
            for handle in 0..metadata.paths() {
                let fw_start = path_start(index, handle, Orientation::Forward);
                let rev_start = path_start(index, handle, Orientation::Reverse);
                let name = FullPathName::from_metadata(metadata, handle).unwrap();
                insert.execute((
                    handle,
                    fw_start.node, fw_start.offset,
                    rev_start.node, rev_start.offset,
                    name.sample, name.contig, name.haplotype, name.fragment
                ))?;
                inserted += 1;
            }
        }
        transaction.commit()?;

        eprintln!("Inserted information on {} paths", inserted);
        Ok(())
    }

    fn index_reference_paths(graph: &GBZ, connection: &mut Connection) -> rusqlite::Result<()> {
        eprintln!("Indexing reference paths");

        // Create the reference path table.
        connection.execute(
            "CREATE TABLE ReferenceIndex (
                path_handle INTEGER NOT NULL,
                path_offset INTEGER NOT NULL,
                node_handle INTEGER NOT NULL,
                node_offset INTEGER NOT NULL,
                PRIMARY KEY (path_handle, path_offset)
            ) STRICT",
            (),
        )?;

        // NOTE: If a reference haplotype is fragmented, the indexed positions will be relative
        // to the start of each fragment.
        let reference_paths = graph.reference_positions(Self::INDEX_INTERVAL, true);
        if reference_paths.is_empty() {
            eprintln!("No reference paths to index");
            return Ok(());
        }

        // Insert the reference positions into the database.
        eprintln!("Inserting indexed positions");
        let transaction = connection.transaction()?;
        {
            let mut set_as_indexed = transaction.prepare(
                "UPDATE Paths SET is_indexed = TRUE WHERE handle = ?1"
            )?;
            let mut insert_position = transaction.prepare(
                "INSERT INTO ReferenceIndex(path_handle, path_offset, node_handle, node_offset)
                VALUES (?1, ?2, ?3, ?4)"
            )?;
            for ref_path in reference_paths.iter() {
                set_as_indexed.execute((ref_path.id,))?;
                for (path_offset, gbwt_position) in ref_path.positions.iter() {
                    insert_position.execute((ref_path.id, path_offset, gbwt_position.node, gbwt_position.offset))?;
                }
            }
        }
        transaction.commit()?;

        Ok(())
    }
}

//-----------------------------------------------------------------------------

/// A database connection to a GAF-base database.
///
/// This structure stores a database connection and some header information.
/// In multi-threaded applications, each thread should have its own connection.
/// [`crate::GAFBaseInterface`] provides a low-level query interface to the database.
/// A set of alignments overlapping with a subgraph can be extracted using the [`crate::ReadSet`] structure.
///
/// # Examples
///
/// ```
/// use gbz_base::{GAFBase, GAFBaseParams, GraphReference};
/// use gbz_base::utils;
/// use simple_sds::serialize;
///
/// let gaf_file = utils::get_test_data("micb-kir3dl1_HG003.gaf.gz");
/// let gbwt_file = None; // Build a new GBWT index.
/// let db_file = serialize::temp_file_name("gaf-base");
///
/// // Create a database that requires a reference graph to use.
/// let graph = GraphReference::None;
/// let params = GAFBaseParams::default();
/// let db = GAFBase::create_from_files(&gaf_file, gbwt_file, &db_file, graph, &params);
/// assert!(db.is_ok());
///
/// // Now open it and check some statistics.
/// let db = GAFBase::open(&db_file);
/// assert!(db.is_ok());
/// let db = db.unwrap();
/// assert_eq!(db.nodes(), 2291);
/// assert_eq!(db.alignments(), 12439);
/// assert!(!db.bidirectional_gbwt());
///
/// drop(db);
/// let _ = std::fs::remove_file(&db_file);
/// ```
#[cfg(feature = "gaf-base")]
#[derive(Debug)]
pub struct GAFBase {
    pub(crate) connection: Connection,
    version: String,
    nodes: usize,
    alignments: usize,
    blocks: usize,
    bidirectional_gbwt: bool,
    tags: Tags,
}

/// Using the database.
#[cfg(feature = "gaf-base")]
impl GAFBase {
    // Key for database version.
    const KEY_VERSION: &'static str = "version";

    /// Current database version.
    pub const VERSION: &'static str = "GAF-base version 4";

    // Key for node count.
    const KEY_NODES: &'static str = "nodes";

    // Key for alignment count.
    const KEY_ALIGNMENTS: &'static str = "alignments";

    // Key for bidirectional GBWT flag.
    const KEY_BIDIRECTIONAL_GBWT: &'static str = "bidirectional_gbwt";

    // Key for database parameters.
    const KEY_PARAMS: &'static str = "params";

    fn get_string_value(tags: &Tags, key: &str) -> String {
        tags.get(key).cloned().unwrap_or_default()
    }

    fn get_numeric_value(tags: &Tags, key: &str) -> Result<usize> {
        let value = Self::get_string_value(tags, key);
        value.parse::<usize>().map_err(|x| Error::invalid_data(format!("Invalid numeric value for key {}: {}", key, x)))
    }

    fn get_boolean_value(tags: &Tags, key: &str) -> Result<bool> {
        let value = Self::get_numeric_value(tags, key)?;
        match value {
            0 => Ok(false),
            1 => Ok(true),
            _ => Err(Error::invalid_data(format!("Invalid boolean value for key {}: {}", key, value))),
        }
    }

    /// Opens a connection to the database in the given file or SQLite `file:` URI.
    ///
    /// Reads the header information.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::Unsupported`](crate::ErrorKind::Unsupported) error if the database is of an unsupported version.
    /// Returns an [`ErrorKind::InvalidData`](crate::ErrorKind::InvalidData) error if the stored header information is corrupt.
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn open<P: AsRef<Path>>(filename: P) -> Result<Self> {
        let flags = OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX | OpenFlags::SQLITE_OPEN_URI;
        let connection = Connection::open_with_flags(filename, flags)?;
        connection.busy_timeout(std::time::Duration::from_secs(60))?;

        // Read all tags from the database.
        let mut get_tags = connection.prepare(
            "SELECT key, value FROM Tags"
        )?;
        let mut tags = Tags::new();
        let mut rows = get_tags.query(())?;
        while let Some(row) = rows.next()? {
            let key: String = row.get(0)?;
            let value: String = row.get(1)?;
            tags.insert(&key, &value);
        }
        drop(rows);
        drop(get_tags);

        let version = Self::get_string_value(&tags, Self::KEY_VERSION);
        if version != Self::VERSION {
            return Err(Error::unsupported(format!("Unsupported database version: {} (expected {})", version, Self::VERSION)));
        }
        let nodes = Self::get_numeric_value(&tags, Self::KEY_NODES)?;
        let alignments = Self::get_numeric_value(&tags, Self::KEY_ALIGNMENTS)?;
        let bidirectional_gbwt = Self::get_boolean_value(&tags, Self::KEY_BIDIRECTIONAL_GBWT)?;

        // Also determine the number of rows in the Alignments table.
        let mut count_rows = connection.prepare(
            "SELECT COUNT(*) FROM Alignments"
        )?;
        let blocks = count_rows.query_row((), |row|
            row.get::<_, usize>(0)
        )?;
        drop(count_rows);

        Ok(GAFBase {
            connection,
            version,
            nodes, alignments, blocks, bidirectional_gbwt,
            tags,
        })
    }

    // TODO: What is the actual interface we want to support?
    /// Executes custom SQLite `PRAGMA` statements on the underlying connection.
    ///
    /// See also [`set_pragma`](Self::set_pragma).
    ///
    /// # Arguments
    ///
    /// * `sql`: One or more semicolon-separated SQLite statements (e.g., `"PRAGMA mmap_size = 67108864;"`).
    ///
    /// # Errors
    ///
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn execute_pragma(&self, sql: &str) -> Result<()> {
        self.connection.execute_batch(sql).map_err(Error::from)
    }

    /// Executes `PRAGMA name = value` on the underlying connection.
    ///
    /// Returns the value that was actually set.
    ///
    /// # Arguments
    ///
    /// * `name`: The name of the SQLite pragma.
    /// * `value`: The value to set for the pragma.
    ///
    /// # Errors
    ///
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn set_pragma<V: ToSql + FromSql>(&self, name: &str, value: V) -> Result<V> {
        let result = self.connection.pragma_update_and_check(
            None, name, &value,
            |result| result.get::<_, V>(0)
        );
        match result {
            Ok(value) => Ok(value),
            Err(rusqlite::Error::QueryReturnedNoRows) => {
                self.connection.pragma_query_value(
                    None, name,
                    |row| row.get::<_, V>(0)
                ).map_err(Error::from)
            },
            Err(err) => Err(Error::from(err)),
        }
    }

    // Returns a prepared statement using the underlying connection.
    pub(crate) fn prepare<'a>(&'a self, sql: &str) -> Result<Statement<'a>> {
        self.connection.prepare(sql).map_err(Error::from)
    }

    /// Returns the filename of the database or an error if there is no filename.
    pub fn filename(&self) -> Option<&str> {
        self.connection.path()
    }

    /// Returns the size of the database file in a human-readable format.
    pub fn file_size(&self) -> Option<String> {
        let filename = self.filename()?;
        utils::file_size(filename)
    }

    /// Returns the version of the database.
    pub fn version(&self) -> &str {
        &self.version
    }

    /// Returns the number of nodes in the graph.
    pub fn nodes(&self) -> usize {
        self.nodes
    }

    /// Returns the number of alignments in the database.
    pub fn alignments(&self) -> usize {
        self.alignments
    }

    /// Returns the number of database rows storing the alignments.
    ///
    /// Each row corresponds to an [`AlignmentBlock`].
    pub fn blocks(&self) -> usize {
        self.blocks
    }

    /// Returns `true` if the paths are stored in a bidirectional GBWT.
    pub fn bidirectional_gbwt(&self) -> bool {
        self.bidirectional_gbwt
    }

    // TODO: Parse tag `KEY_PARAMS` and have an interface to report the database construction parameters.

    /// Returns all tags stored in the database.
    pub fn tags(&self) -> &Tags {
        &self.tags
    }

    /// Returns the stable graph name (pggname) for the graph used as the reference for the alignments.
    ///
    /// Returns an error if the tags cannot be parsed.
    pub fn graph_name(&self) -> Result<GraphName> {
        GraphName::from_tags(self.tags()).map_err(Error::invalid_data)
    }
}

//-----------------------------------------------------------------------------

// Statistics for the encoded alignments in the database.
#[cfg(feature = "gaf-base")]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
 struct AlignmentStats {
    pub alignments: usize,
    pub start_bytes: usize,
    pub name_bytes: usize,
    pub quality_bytes: usize,
    pub difference_bytes: usize,
    pub flag_bytes: usize,
    pub number_bytes: usize,
    pub optional_bytes: usize,
}

#[cfg(feature = "gaf-base")]
impl AlignmentStats {
    pub fn new() -> Self {
        Self {
            alignments: 0,
            start_bytes: 0,
            name_bytes: 0,
            quality_bytes: 0,
            difference_bytes: 0,
            flag_bytes: 0,
            number_bytes: 0,
            optional_bytes: 0,
        }
    }

    pub fn update(&mut self, block: &AlignmentBlock) {
        self.alignments += block.len();
        self.start_bytes += block.gbwt_starts.len();
        self.name_bytes += block.names.len();
        self.quality_bytes += block.quality_strings.len();
        self.difference_bytes += block.difference_strings.len();
        self.flag_bytes += block.flags.bytes();
        self.number_bytes += block.numbers.len();
        self.optional_bytes += block.optional.len();
    }
}

/// GAF-base construction parameters.
#[cfg(feature = "gaf-base")]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GAFBaseParams {
    /// Number of alignments in a block (database row).
    ///
    /// Default: [`Self::BLOCK_SIZE`].
    /// Note that values `0` and `1` are functionally equivalent.
    pub block_size: usize,

    /// GBWT construction buffer size in nodes.
    ///
    /// Default: [`Self::GBWT_BUFFER_SIZE`].
    /// Note that the buffer grows automatically if a path is longer than the initial buffer size.
    pub gbwt_buffer_size: usize,

    /// Build a reference-free GAF-base that stores sequences in table `Nodes`.
    ///
    /// Default: `false`.
    pub reference_free: bool,

    /// Store base quality strings for the alignments.
    ///
    /// Default: `true`.
    pub store_quality_strings: bool,

    /// Store unknown optional fields with the alignments.
    ///
    /// Default: `true`.
    pub store_optional_fields: bool,
}

#[cfg(feature = "gaf-base")]
impl GAFBaseParams {
    /// Default block size in alignments.
    pub const BLOCK_SIZE: usize = 1000;

    /// Block size with the long read preset.
    pub const LONG_READ_BLOCK_SIZE: usize = 10;

    /// Default GBWT construction buffer size in nodes.
    pub const GBWT_BUFFER_SIZE: usize = 100_000_000;

    /// Available presets.
    pub const PRESETS: [&'static str; 3] = [ "default", "short", "long" ];

    /// Returns parameters with the given preset.
    ///
    /// Returns an error if the preset is unknown.
    /// Available presets are [`Self::PRESETS`].
    pub fn with_preset(preset: &str) -> Result<Self> {
        match preset {
            "default" | "short" => Ok(Self::default()),
            "long" => Ok(Self {
                block_size: Self::LONG_READ_BLOCK_SIZE,
                ..Self::default()
            }),
            _ => Err(Error::invalid_query(format!("Unknown preset: {}", preset))),
        }
    }

    // TODO: from_json

    /// Returns a JSON description of the parameters that can be stored as a tag.
    pub fn to_json(&self) -> String {
        let mut fields = Vec::new();
        if self.reference_free {
            fields.push(JSONValue::String(String::from("reference_free")));
        }
        if self.store_quality_strings {
            fields.push(JSONValue::String(String::from("quality_strings")));
        }
        if self.store_optional_fields {
            fields.push(JSONValue::String(String::from("optional")));
        }
        let fields = JSONValue::Array(fields);
        let json = JSONValue::Object(vec![
            (String::from("block_size"), JSONValue::Number(self.block_size)),
            (String::from("fields"), fields),
        ]);
        json.to_string()
    }
}

#[cfg(feature = "gaf-base")]
impl Default for GAFBaseParams {
    fn default() -> Self {
        Self {
            block_size: Self::BLOCK_SIZE,
            gbwt_buffer_size: Self::GBWT_BUFFER_SIZE,
            reference_free: false,
            store_quality_strings: true,
            store_optional_fields: true,
        }
    }
}

//-----------------------------------------------------------------------------

// NOTE: If we are willing to use a reference, we could reuse `edges` in the `Nodes` table from it.

/// Creating the database.
#[cfg(feature = "gaf-base")]
impl GAFBase {
    /// Creates a new database from the alignments in file `gaf_file` and stores the database in file `db_file`.
    ///
    /// A unidirectional or bidirectional GBWT index can be provided in file `gbwt_file`.
    /// Path `i` in the GBWT index corresponds to line `i` in the GAF file.
    /// If a GBWT file is not provided, a new unidirectional index will be built in the background.
    /// This will use a significant amount of memory, but it should not be the bottleneck of the construction.
    ///
    /// If the parameters indicate that node sequences should be stored in the database, a GBZ-compatible graph must be provided.
    ///
    /// # Arguments
    ///
    /// * `gaf_file`: GAF file storing the alignments. Can be gzip-compressed.
    /// * `gbwt_file`: An optional GBWT file storing the target paths.
    /// * `db_file`: Output database file.
    /// * `graph`: A GBZ-compatible graph for building a reference-free database, or [`GraphReference::None`] for a reference-based one.
    /// * `params`: Construction parameters.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::Io`](crate::ErrorKind::Io) error if the GAF file cannot be opened.
    /// Returns an [`ErrorKind::InvalidQuery`](crate::ErrorKind::InvalidQuery) error if the database already exists, if trying to build a reference-free
    /// GAF-base without a graph, or if the graph is not a valid reference for the alignments.
    /// Returns an [`ErrorKind::InvalidData`](crate::ErrorKind::InvalidData) error if the GAF file cannot be parsed.
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn create_from_files(
        gaf_file: &Path, gbwt_file: Option<&Path>, db_file: &Path,
        graph: GraphReference<'_, '_>,
        params: &GAFBaseParams
    ) -> Result<()> {
        if let Some(gbwt_file) = gbwt_file {
            eprintln!("Loading GBWT index {}", gbwt_file.display());
            let index: Arc<GBWT> = Arc::new(serialize::load_from(gbwt_file)?);
            Self::create(gaf_file, Some(index), db_file, graph, params)
        } else {
            Self::create(gaf_file, None, db_file, graph, params)
        }
    }

    /// Creates a new database from the alignments in file `gaf_file` and stores the database in file `db_file`.
    ///
    /// A unidirectional or bidirectional GBWT index can be provided.
    /// Path `i` in the GBWT index corresponds to line `i` in the GAF file.
    /// If a GBWT index is not provided, a new unidirectional index will be built in the background.
    /// This will use a significant amount of memory, but it should not be the bottleneck of the construction.
    ///
    /// If the parameters indicate that node sequences should be stored in the database, a GBZ-compatible graph must be provided.
    ///
    /// # Arguments
    ///
    /// * `gaf_file`: GAF file storing the alignments. Can be gzip-compressed.
    /// * `index`: An optional GBWT index storing the target paths.
    /// * `db_file`: Output database file.
    /// * `graph`: A GBZ-compatible graph for building a reference-free database, or [`GraphReference::None`] for a reference-based one.
    /// * `params`: Construction parameters.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::Io`](crate::ErrorKind::Io) error if the GAF file cannot be opened.
    /// Returns an [`ErrorKind::InvalidQuery`](crate::ErrorKind::InvalidQuery) error if the database already exists, if trying to build a reference-free
    /// GAF-base without a graph, or if the graph is not a valid reference for the alignments.
    /// Returns an [`ErrorKind::InvalidData`](crate::ErrorKind::InvalidData) error if the GAF file cannot be parsed.
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn create<P: AsRef<Path>, Q: AsRef<Path>>(
        gaf_file: P, index: Option<Arc<GBWT>>, db_file: Q,
        graph: GraphReference<'_, '_>,
        params: &GAFBaseParams
    ) -> Result<()> {
        eprintln!("Creating database {}", db_file.as_ref().display());
        if binaries::file_exists(&db_file) {
            return Err(Error::invalid_query(format!("Database {} already exists", db_file.as_ref().display())));
        }

        // We will only use the graph if we actually need it.
        let mut graph = graph;
        if params.reference_free {
            if graph.is_none() {
                return Err(Error::invalid_query("The construction of a reference-free GAF-base requires a graph"));
            }
        } else {
            graph = GraphReference::None;
        }

        // Parse GAF headers and check that the graph is a valid reference.
        let mut gaf_file = utils::open_file(gaf_file)?;
        let aln_name = Self::parse_gaf_headers(&mut gaf_file)?;
        let graph_name = graph.graph_name()?;
        utils::require_valid_reference(&aln_name, &graph_name)?;

        // `insert_alignments` consumes the connection, as it is moved to another thread.
        let connection = Connection::open(&db_file)?;
        let built_index = Self::insert_alignments(index.clone(), gaf_file, connection, params)?;
        eprintln!("Database size: {}", utils::file_size(&db_file).unwrap_or_else(|| String::from("unknown")));
        let actual_index = match (&index, &built_index) {
            (Some(index), None) => index.as_ref(),
            (None, Some(index)) => index,
            _ => return Err(Error::internal("Logic error in GBWT handling")),
        };

        let mut connection = Connection::open(&db_file)?;
        let nodes = Self::insert_nodes(actual_index, graph, &mut connection)?;
        eprintln!("Database size: {}", utils::file_size(&db_file).unwrap_or_else(|| String::from("unknown")));

        Self::insert_tags(actual_index, nodes, &aln_name, &mut connection, params)?;
        eprintln!("Database size: {}", utils::file_size(&db_file).unwrap_or_else(|| String::from("unknown")));

        Ok(())
    }

    fn parse_gaf_headers(gaf_file: &mut impl BufRead) -> Result<GraphName> {
        let header_lines = formats::read_gaf_header_lines(gaf_file)?;
        Ok(GraphName::from_header_lines(&header_lines).unwrap_or_default())
    }

    // Returns the number of paths / alignments in the GBWT index.
    fn gbwt_paths(index: &GBWT) -> usize {
        if index.is_bidirectional() { index.sequences() / 2 } else { index.sequences() }
    }

    // We also include tags parsed from GAF headers.
    fn insert_tags(index: &GBWT, nodes: usize, aln_name: &GraphName, connection: &mut Connection, params: &GAFBaseParams) -> Result<()> {
        eprintln!("Inserting header and tags");

        // Create the tags table.
        connection.execute(
            "CREATE TABLE Tags (
                key TEXT PRIMARY KEY,
                value TEXT NOT NULL
            ) STRICT",
            (),
        )?;

        // We currently only care about tags related to stable graph names.
        let mut additional_tags = Tags::new();
        aln_name.set_tags(&mut additional_tags);

        // Insert header and selected tags.
        let mut inserted = 0;
        let transaction = connection.transaction()?;
        {
            let mut insert = transaction.prepare(
                "INSERT INTO Tags(key, value) VALUES (?1, ?2)"
            )?;

            let alignments = Self::gbwt_paths(index);
            insert.execute((Self::KEY_VERSION, Self::VERSION))?;
            insert.execute((Self::KEY_NODES, nodes))?;
            insert.execute((Self::KEY_ALIGNMENTS, alignments))?;
            let bidirectional: usize = if index.is_bidirectional() { 1 } else { 0 };
            insert.execute((Self::KEY_BIDIRECTIONAL_GBWT, bidirectional))?;
            insert.execute((Self::KEY_PARAMS, params.to_json()))?;
            inserted += 5;

            for (key, value) in additional_tags.iter() {
                insert.execute((key, value))?;
                inserted += 1;
            }
        }
        transaction.commit()?;

        eprintln!("Inserted {} key-value pairs", inserted);

        Ok(())
    }

    // Returns the number of nodes in the graph.
    fn insert_nodes(index: &GBWT, graph: GraphReference<'_, '_>, connection: &mut Connection) -> Result<usize> {
        eprintln!("Inserting nodes");

        // Create the nodes table.
        // In a reference-based GAF-base, `sequence` will be empty.
        // In a reference-free GAF-base, it will store the sequence label.
        connection.execute(
            "CREATE TABLE Nodes (
                handle INTEGER PRIMARY KEY,
                edges BLOB NOT NULL,
                bwt BLOB NOT NULL,
                sequence BLOB NOT NULL
            ) STRICT",
            (),
        )?;

        // Insert the nodes.
        let mut inserted = 0;
        let mut graph = graph;
        let transaction = connection.transaction()?;
        {
            let mut insert = transaction.prepare(
                "INSERT INTO Nodes(handle, edges, bwt, sequence) VALUES (?1, ?2, ?3, ?4)"
            )?;
            let bwt: &BWT = index.as_ref();
            for record_id in bwt.id_iter() {
                if record_id == gbz::ENDMARKER {
                    continue;
                }
                let handle = index.record_to_node(record_id);
                let (edge_bytes, bwt_bytes) = bwt.compressed_record(record_id).unwrap();
                let sequence = if graph.is_none() {
                    Vec::new()
                } else {
                    let record = graph.gbz_record(handle)?;
                    utils::encode_sequence(record.sequence())
                };
                insert.execute((handle, edge_bytes, bwt_bytes, sequence))?;
                inserted += 1;
            }
        }
        transaction.commit()?;

        eprintln!("Inserted {} node records", inserted);
        Ok(inserted / 2)
    }

    // This returns a GBWT index on success if and only if one was not provided.
    fn insert_alignments(
        index: Option<Arc<GBWT>>,
        gaf_file: Box<dyn BufRead>,
        connection: Connection,
        params: &GAFBaseParams
    ) -> Result<Option<GBWT>> {
        eprintln!("Inserting alignments");
        let mut gaf_file = gaf_file;
        let mut connection = connection;

        // min_handle and max_handle will be NULL for a block of unaligned reads.
        // read_length will be NULL if the lengths vary within the block.
        connection.execute(
            "CREATE TABLE Alignments (
                id INTEGER PRIMARY KEY,
                min_handle INTEGER,
                max_handle INTEGER CHECK (min_handle <= max_handle),
                alignments INTEGER NOT NULL,
                read_length INTEGER,
                gbwt_starts BLOB NOT NULL,
                names BLOB NOT NULL,
                quality_strings BLOB NOT NULL,
                difference_strings BLOB NOT NULL,
                flags BLOB NOT NULL,
                numbers BLOB NOT NULL,
                optional BLOB NOT NULL
            ) STRICT",
            (),
        )?;

        // TODO: Use rtree?
        // Create indexes for min/max nodes.
        connection.execute(
            "CREATE INDEX AlignmentNodeInterval
                ON Alignments(min_handle, max_handle)",
            (),
        )?;

        // The main thread parses the GAF file and sends blocks of alignments to an encoder thread.
        // That thread sends the encoded blocks to a third thread that inserts them into the database.
        // If something fails within a thread, it sends an error message to the next thread and stops.
        // If a thread receives an error message, it passes it through and stops. If a thread fails to
        // send an `Ok` message, it indicates that the receiver has already reported an error and stopped.
        let (to_encoder, from_parser) = mpsc::sync_channel(4);
        let (to_insert, from_encoder) = mpsc::sync_channel(4);
        let (to_report, from_insert) = mpsc::sync_channel(1);

        // Encoder thread.
        let expected_alignments = index.as_ref().map(|index| Self::gbwt_paths(index.as_ref()));
        let build_gbwt = index.is_none();
        let encoder_thread = thread::spawn(move || {
            let mut alignment_id = 0;
            let mut source = if let Some(index) = index.as_ref() {
                PathStartSource::from(index.as_ref())
            } else {
                PathStartSource::new()
            };
            loop {
                // This can only fail if the sender is disconnected.
                let block: Result<Vec<Alignment>> = from_parser.recv().unwrap();
                match block {
                    Ok(block) => {
                        let encoded = AlignmentBlock::new(&block, &mut source, alignment_id);
                        match encoded {
                            Ok(data) => {
                                // Failure to send indicates that the receiver has already failed.
                                if to_insert.send(Ok(data)).is_err() {
                                    return;
                                }
                            },
                            Err(message) => {
                                let _ = to_insert.send(Err(message));
                                return;
                            }
                        }
                        alignment_id += block.len();
                        if block.is_empty() {
                            // An empty block indicates that we are done.
                            return;
                        }
                    },
                    Err(message) => {
                        let _ = to_insert.send(Err(message));
                        return;
                    },
                }
            }
        });

        // Insertion thread.
        let insert_thread = thread::spawn(move || {
            let transaction = connection.transaction().map_err(Error::database);
            if let Err(message) = transaction {
                let _ = to_report.send(Err(message));
                return;
            }
            let transaction = transaction.unwrap();

            let insert = transaction.prepare(
                "INSERT INTO
                    Alignments(min_handle, max_handle, alignments, read_length, gbwt_starts, names, quality_strings, difference_strings, flags, numbers, optional)
                    VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11)"
            ).map_err(Error::database);
            if let Err(message) = insert {
                let _ = to_report.send(Err(message));
                return;
            }
            let mut insert = insert.unwrap();

            let mut statistics = AlignmentStats::new();
            loop {
                // This can only fail if the sender is disconnected.
                let block: Result<AlignmentBlock> = from_encoder.recv().unwrap();
                match block {
                    Ok(block) => {
                        if block.is_empty() {
                            // An empty block indicates that we are done.
                            break;
                        }
                        statistics.update(&block);
                        let result = insert.execute((
                            block.min_handle, block.max_handle, block.alignments, block.read_length,
                            block.gbwt_starts, block.names,
                            block.quality_strings, block.difference_strings,
                            block.flags.as_ref(), block.numbers, block.optional
                        )).map_err(Error::database);
                        if let Err(message) = result {
                            let _ = to_report.send(Err(message));
                            return;
                        }
                    },
                    Err(message) => {
                        let _ = to_report.send(Err(message));
                        return;
                    },
                }
            }

            drop(insert);
            let result = transaction.commit().map_err(Error::database);
            if let Err(message) = result {
                let _ = to_report.send(Err(message));
                return;
            }
            let _ = to_report.send(Ok(statistics));
        });

        // TODO: Maybe we should start a new block when the min node changes and the block is large enough.
        // Main thread that parses the alignments and builds a GBWT index in
        // the background if needed. If we get an error in this thread, we pass
        // it through the other threads and stop.
        let mut line_num: usize = 0;
        let mut unaligned_block = false;
        let mut block: Vec<Alignment> = Vec::new();
        let mut failed = false;
        let mut builder = if build_gbwt {
            Some(GBWTBuilder::new(false, false, params.gbwt_buffer_size))
        } else {
            None
        };
        let mut buf: Vec<u8> = Vec::new();
        loop {
            buf.clear();
            let len = gaf_file.read_until(b'\n', &mut buf).map_err(Error::io);
            match len {
                Ok(len) => {
                    if len == 0 {
                        // End of file.
                        break;
                    }
                },
                Err(message) => {
                    let _ = to_encoder.send(Err(message));
                    failed = true;
                    break;
                },
            };
            if formats::is_gaf_header_line(&buf) {
                // We should not encounter header lines between alignment lines.
                line_num += 1;
                continue;
            }
            let aln = Alignment::from_gaf(&buf).map_err(
                |x| Error::invalid_data(format!("Failed to parse the alignment on line {}: {}", line_num, x))
            );
            match aln {
                Ok(aln) => {
                    if let Some(builder) = &mut builder
                        && let Err(msg) = builder.insert(aln.target_path().unwrap(), None) {
                        let _ = to_encoder.send(Err(Error::invalid_data(msg)));
                        failed = true;
                        break;
                    }
                    let mut aln = aln;
                    if !params.store_quality_strings {
                        aln.base_quality.clear();
                    }
                    if !params.store_optional_fields {
                        aln.optional.clear();
                    }
                    if aln.is_unaligned() != unaligned_block {
                        // We have a new block.
                        if !block.is_empty() {
                            // Failure to send indicates that the receiver has already failed.
                            if to_encoder.send(Ok(block)).is_err() {
                                block = Vec::new();
                                failed = true;
                                break;
                            }
                            block = Vec::new();
                        }
                        unaligned_block = aln.is_unaligned();
                    }
                    block.push(aln);
                    if block.len() >= params.block_size {
                        // Failure to send indicates that the receiver has already failed.
                        if to_encoder.send(Ok(block)).is_err() {
                            block = Vec::new();
                            failed = true;
                            break;
                        }
                        block = Vec::new();
                    }
                },
                Err(message) => {
                    let _ = to_encoder.send(Err(message));
                    failed = true;
                    break;
                },
            }
            line_num += 1;
        }

        // Send the last block and a termination signal.
        // Then wait for the threads to finish and get the number of inserted alignments.
        if !failed {
            // If we fail here, the other threads have already failed, and we will get
            // an error message from `from_insert`.
            if !block.is_empty() {
                let _ = to_encoder.send(Ok(block));
            }
            let _ = to_encoder.send(Ok(Vec::new()));
        }
        let _ = encoder_thread.join();
        let _ = insert_thread.join();
        let statistics = from_insert.recv().unwrap()?;

        eprintln!("Inserted information on {} alignments", statistics.alignments);
        if let Some(expected_alignments) = expected_alignments && statistics.alignments != expected_alignments {
            eprintln!("Warning: Expected {} alignments", expected_alignments);
        }
        eprintln!(
            "Field sizes: gbwt_starts {}, names {}, quality_strings {}, difference_strings {}, flags {}, numbers {}, optional {}",
            utils::human_readable_size(statistics.start_bytes),
            utils::human_readable_size(statistics.name_bytes),
            utils::human_readable_size(statistics.quality_bytes),
            utils::human_readable_size(statistics.difference_bytes),
            utils::human_readable_size(statistics.flag_bytes),
            utils::human_readable_size(statistics.number_bytes),
            utils::human_readable_size(statistics.optional_bytes),
        );

        // Finally build the GBWT index.
        if let Some(builder) = builder {
            eprintln!("Finishing GBWT construction");
            let index = builder.build().map_err(Error::invalid_data)?;
            eprintln!("GBWT index: {} sequences of total length {}", index.sequences(), index.len());
            Ok(Some(index))
        } else {
            Ok(None)
        }
    }
}

//-----------------------------------------------------------------------------

/// A record for an oriented node.
///
/// The record corresponds to one row in table `Nodes`.
/// It stores the information in a GBWT node record ([`Record`]) and the sequence of the node in the correct orientation.
/// The edges and the sequence are decompressed, while the BWT fragment remains in compressed form.
///
/// If the node is a boundary node in a top-level chain, there may also be a link to the next node in the chain.
/// That requires that the link was also present in the source of the record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GBZRecord {
    handle: usize,
    edges: Vec<Pos>,
    bwt: Vec<u8>,
    sequence: Vec<u8>,
    next: Option<usize>,
}

impl GBZRecord {
    // TODO: add next from chains?
    /// Creates a new GBZ record from the given GBZ graph and node handle.
    ///
    /// Returns [`None`] if the node does not exist in the graph.
    pub fn from_gbz(graph: &GBZ, handle: usize) -> Option<Self> {
        let node_id = support::node_id(handle);
        if !graph.has_node(node_id) {
            return None;
        }

        let index: &GBWT = graph.as_ref();
        let bwt_records: &BWT = index.as_ref();
        let record_id = index.node_to_record(handle);
        let (edge_bytes, bwt_bytes) = bwt_records.compressed_record(record_id)?;
        let (edges, _) = Record::decompress_edges(edge_bytes)?;
        let bwt = bwt_bytes.to_vec();
        let sequence = graph.sequence(node_id)?;
        let sequence = if support::node_orientation(handle) == Orientation::Forward {
            sequence.to_vec()
        } else {
            support::reverse_complement(sequence)
        };
        let next = None;

        Some(GBZRecord { handle, edges, bwt, sequence, next })
    }

    /// Creates a new GBZ record from the raw parts.
    ///
    /// This is primarily for testing.
    ///
    /// # Safety
    ///
    /// This is probably safe, even if the record breaks some invariants.
    /// However, I do not have the time and the energy to determine the consequences.
    #[doc(hidden)]
    pub unsafe fn from_raw_parts(handle: usize, edges: Vec<Pos>, bwt: Vec<u8>, sequence: Vec<u8>, next: Option<usize>) -> Self {
        GBZRecord { handle, edges, bwt, sequence, next }
    }

    /// Returns a GBWT record based on this record.
    ///
    /// The lifetime of the returned record is tied to this record.
    /// Note that node handle will be used as the record id.
    /// In an actual GBWT record, it would be the offset of the record in [`BWT`].
    /// See [`Self::to_gbwt_record_with_id`] for a version that assigns a specific record id.
    ///
    /// # Panics
    ///
    /// Will panic if the record would be empty.
    /// This should never happen with a valid database.
    pub fn to_gbwt_record(&self) -> Record<'_> {
        self.to_gbwt_record_with_id(self.handle)
    }

    /// Returns a GBWT record based on this record, with the given record id.
    ///
    /// See also [`Self::to_gbwt_record`].
    ///
    /// # Panics
    ///
    /// Will panic if the record would be empty.
    /// This should never happen with a valid database.
    pub fn to_gbwt_record_with_id(&self, record_id: usize) -> Record<'_> {
        if self.edges.is_empty() {
            panic!("GBZRecord::to_gbwt_record_with_id: Empty record");
        }
        unsafe { Record::from_raw_parts(record_id, self.edges.clone(), &self.bwt) }
    }

    /// Returns the handle of the record.
    ///
    /// The handle is a [`GBWT`] node identifier.
    #[inline]
    pub fn handle(&self) -> usize {
        self.handle
    }

    /// Returns the node identifier of the record.
    #[inline]
    pub fn id(&self) -> usize {
        support::node_id(self.handle)
    }

    /// Returns the orientation of the record.
    #[inline]
    pub fn orientation(&self) -> Orientation {
        support::node_orientation(self.handle)
    }

    /// Returns an iterator over the handles of successor nodes.
    #[inline]
    pub fn successors(&self) -> impl Iterator<Item = usize> + '_ {
        self.edges.iter().filter(|x| x.node != gbz::ENDMARKER).map(|x| x.node)
    }

    /// Returns an iterator over the outgoing edges from the record.
    ///
    /// Each edge is a pair consisting of a destination node handle and a offset in the corresponding GBWT record.
    /// The edges are sorted by destination node.
    /// This iterator does not list the possible edge to [`gbz::ENDMARKER`], as it only exists for technical purposes.
    #[inline]
    pub fn edges(&self) -> impl Iterator<Item = Pos> + '_ {
        self.edges.iter().filter(|x| x.node != gbz::ENDMARKER).copied()
    }

    /// Returns the slice of edges stored in the record.
    ///
    /// Each edge is a pair consisting of a destination node handle and a offset in the corresponding GBWT record.
    /// The edges are sorted by destination node.
    /// This slice does not list the possible edge to [`gbz::ENDMARKER`], as it only exists for technical purposes.
    pub(crate) fn edges_slice(&self) -> &[Pos] {
        if !self.edges.is_empty() && self.edges[0].node == gbz::ENDMARKER {
            return &self.edges[1..];
        }
        &self.edges
    }

    /// Returns the sequence of the record.
    ///
    /// This is the sequence of the node in the correct orientation.
    /// The sequence is a valid [`String`] over the alphabet `ACGTN`.
    #[inline]
    pub fn sequence(&self) -> &[u8] {
        &self.sequence
    }

    /// Consumes the record and returns the sequence.
    #[inline]
    pub fn into_sequence(self) -> Vec<u8> {
        self.sequence
    }

    /// Returns the length of the sequence stored in the record.
    #[inline]
    pub fn sequence_len(&self) -> usize {
        self.sequence.len()
    }

    /// Returns the next handle for the next boundary node in the chain, or [`None`] if there is none.
    #[inline]
    pub fn next(&self) -> Option<usize> {
        self.next
    }
}

//-----------------------------------------------------------------------------

/// A record for a path in the graph.
///
/// The record corresponds to one row in table `Paths`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GBZPath {
    /// Path handle / identifier of the path in the original graph.
    pub handle: usize,

    /// Starting position of the path in the forward orientation.
    pub fw_start: Pos,

    /// Starting position of the path in the reverse orientation.
    pub rev_start: Pos,

    /// Path name.
    pub name: FullPathName,

    /// Has this path been indexed for random access with [`GraphInterface::indexed_position`]?
    pub is_indexed: bool,
}

impl GBZPath {
    /// Returns a string representation of the path name.
    pub fn name(&self) -> String {
        self.name.to_string()
    }

    /// Creates a new path record from the given GBZ graph and a path identifier.
    pub fn with_id(graph: &GBZ, path_id: usize) -> Option<Self> {
        let metadata = graph.metadata()?;
        let index: &GBWT = graph.as_ref();
        let fw_start = path_start(index, path_id, Orientation::Forward);
        let rev_start = path_start(index, path_id, Orientation::Reverse);
        let name = FullPathName::from_metadata(metadata, path_id)?;
        Some(GBZPath {
            handle: path_id,
            fw_start, rev_start,
            name,
            is_indexed: false,
        })
    }

    /// Creates a new path record from the given GBZ graph and path name.
    ///
    /// The fragment field is assumed to be an offset in the haplotype.
    /// If the haplotype is fragmented, this returns the last fragment starting at or before the given offset.
    pub fn with_name(graph: &GBZ, name: &FullPathName) -> Option<Self> {
        let metadata = graph.metadata()?;
        let path_id = metadata.find_fragment(name)?;
        let index: &GBWT = graph.as_ref();
        let fw_start = path_start(index, path_id, Orientation::Forward);
        let rev_start = path_start(index, path_id, Orientation::Reverse);
        Some(GBZPath {
            handle: path_id,
            fw_start, rev_start,
            name: FullPathName::from_metadata(metadata, path_id)?,
            is_indexed: false,
        })
    }
}

impl AsRef<FullPathName> for GBZPath {
    fn as_ref(&self) -> &FullPathName {
        &self.name
    }
}

//-----------------------------------------------------------------------------

/// Database query interface.
///
/// This structure stores prepared statements for accessing the graph.
///
/// # Examples
///
/// ```
/// use gbz_base::{GBZBase, GraphInterface};
/// use gbz::{Orientation, FullPathName};
/// use gbz::support;
/// use simple_sds::serialize;
/// use std::fs;
///
/// // Create the database.
/// let gbz_file = support::get_test_data("example.gbz");
/// let db_file = serialize::temp_file_name("graph-interface");
/// let result = GBZBase::create_from_files(&gbz_file, None, &db_file);
/// assert!(result.is_ok());
///
/// // Open the database and create a graph interface.
/// let database = GBZBase::open(&db_file).unwrap();
/// let mut interface = GraphInterface::new(&database).unwrap();
///
/// // The example graph does not have a reference samples tag.
/// assert!(interface.gbwt_tag("reference_samples").unwrap().is_none());
///
/// // Node 21 with edges to 22 and 23, all in forward orientation.
/// let id = 21;
/// let orientation = Orientation::Forward;
/// let handle = support::encode_node(id, orientation);
/// let record = interface.record(handle).unwrap().unwrap();
/// assert_eq!(record.id(), id);
/// assert_eq!(record.orientation(), orientation);
/// let successors: Vec<usize> = record.successors().collect();
/// assert_eq!(
///     successors,
///     vec![
///         support::encode_node(22, Orientation::Forward),
///         support::encode_node(23, Orientation::Forward)
///     ]
/// );
///
/// // Reference path for contig B goes from 21 to 22.
/// let path_name = FullPathName::generic("B");
/// let path = interface.find_path(&path_name).unwrap().unwrap();
/// assert_eq!(path.fw_start.node, handle);
/// let next = record.to_gbwt_record().lf(path.fw_start.offset).unwrap();
/// assert_eq!(next.node, support::encode_node(22, Orientation::Forward));
///
/// // The first indexed position is at the start of the path.
/// assert!(path.is_indexed);
/// let indexed_pos = interface.indexed_position(path.handle, 3).unwrap().unwrap();
/// assert_eq!(indexed_pos, (0, path.fw_start));
///
/// // Clean up.
/// drop(interface);
/// drop(database);
/// fs::remove_file(&db_file).unwrap();
/// ```
#[derive(Debug)]
pub struct GraphInterface<'a> {
    get_tag: Statement<'a>,
    get_tags: Statement<'a>,
    get_record: Statement<'a>,
    get_path: Statement<'a>,
    find_path: Statement<'a>,
    paths_for_sample: Statement<'a>,
    indexed_position: Statement<'a>,
}

impl<'a> GraphInterface<'a> {
    /// Returns a new interface to the given database.
    ///
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    pub fn new(database: &'a GBZBase) -> Result<Self> {
        let get_tag = database.prepare(
            "SELECT value FROM Tags WHERE key = ?1"
        )?;

        let get_tags = database.prepare(
            "SELECT key, value FROM Tags WHERE key LIKE ?1"
        )?;

        let get_record = database.prepare(
            "SELECT edges, bwt, sequence, next FROM Nodes WHERE handle = ?1"
        )?;

        let get_path = database.prepare(
            "SELECT * FROM Paths WHERE handle = ?1"
        )?;

        let find_path = database.prepare(
            "SELECT * FROM Paths
            WHERE sample = ?1 AND contig = ?2 AND haplotype = ?3 AND fragment <= ?4
            ORDER BY fragment DESC
            LIMIT 1"
        )?;

        let paths_for_sample = database.prepare(
            "SELECT * FROM Paths WHERE sample = ?1"
        )?;

        let indexed_position = database.prepare(
            "SELECT path_offset, node_handle, node_offset FROM ReferenceIndex
            WHERE path_handle = ?1 AND path_offset <= ?2
            ORDER BY path_offset DESC
            LIMIT 1"
        )?;

        Ok(GraphInterface {
            get_tag, get_tags,
            get_record,
            get_path, find_path, paths_for_sample,
            indexed_position,
        })
    }

    /// Returns the value of the [`GBWT`] tag with the given key, or [`None`] if the tag does not exist.
    #[deprecated(note = "Use `gbwt_tag` instead")]
    pub fn get_gbwt_tag(&mut self, key: &str) -> Result<Option<String>> {
        self.gbwt_tag(key)
    }

    /// Returns the value of the [`GBWT`] tag with the given key, or [`None`] if the tag does not exist.
    pub fn gbwt_tag(&mut self, key: &str) -> Result<Option<String>> {
        let key = format!("{}{}", GBZBase::KEY_GBWT, key);
        self.get_tag.query_row(
            (key,),
            |row| row.get(0)
        ).optional().map_err(Error::database)
    }

    /// Returns the value of the [`GBZ`] tag with the given key, or [`None`] if the tag does not exist.
    #[deprecated(note = "Use `gbz_tag` instead")]
    pub fn get_gbz_tag(&mut self, key: &str) -> Result<Option<String>> {
        self.gbz_tag(key)
    }

    /// Returns the value of the [`GBZ`] tag with the given key, or [`None`] if the tag does not exist.
    pub fn gbz_tag(&mut self, key: &str) -> Result<Option<String>> {
        let key = format!("{}{}", GBZBase::KEY_GBZ, key);
        self.get_tag.query_row(
            (key,),
            |row| row.get(0)
        ).optional().map_err(Error::database)
    }

    // Returns all tags with the given prefix.
    fn get_tags_with_prefix(&mut self, prefix: &str) -> Result<Tags> {
        let mut tags = Tags::new();
        let pattern = format!("{}%", prefix);
        let mut rows = self.get_tags.query((pattern,))?;
        while let Some(row) = rows.next()? {
            let key: String = row.get(0)?;
            let value: String = row.get(1)?;
            let key = key.trim_start_matches(prefix).to_string();
            tags.insert(&key, &value);
        }
        Ok(tags)
    }

    /// Returns all [`GBWT`] tags.
    #[deprecated(note = "Use `gbwt_tags` instead")]
    pub fn get_gbwt_tags(&mut self) -> Result<Tags> {
        self.gbwt_tags()
    }

    /// Returns all [`GBWT`] tags.
    pub fn gbwt_tags(&mut self) -> Result<Tags> {
        self.get_tags_with_prefix(GBZBase::KEY_GBWT)
    }

    /// Returns all [`GBZ`] tags.
    #[deprecated(note = "Use `gbz_tags` instead")]
    pub fn get_gbz_tags(&mut self) -> Result<Tags> {
        self.gbz_tags()
    }

    /// Returns all [`GBZ`] tags.
    pub fn gbz_tags(&mut self) -> Result<Tags> {
        self.get_tags_with_prefix(GBZBase::KEY_GBZ)
    }

    /// Returns the stable graph name (pggname) for the graph.
    ///
    /// Passes through any [`ErrorKind::Database`](crate::ErrorKind::Database) errors.
    /// Returns an empty name if the corresponding GBZ tags cannot be parsed.
    pub fn graph_name(&mut self) -> Result<GraphName> {
        let tags = self.gbz_tags()?;
        Ok(GraphName::from_tags(&tags).unwrap_or_default())
    }

    /// Returns the node record for the given handle, or [`None`] if the node does not exist.
    #[deprecated(note = "Use `record` instead")]
    pub fn get_record(&mut self, handle: usize) -> Result<Option<GBZRecord>> {
        self.record(handle)
    }

    /// Returns the node record for the given handle, or [`None`] if the node does not exist.
    pub fn record(&mut self, handle: usize) -> Result<Option<GBZRecord>> {
        self.get_record.query_row(
            (handle,),
            |row| {
                let edge_bytes: Vec<u8> = row.get(0)?;
                let (edges, _) = Record::decompress_edges(&edge_bytes).unwrap();
                let bwt: Vec<u8> = row.get(1)?;
                let encoded_sequence: Vec<u8> = row.get(2)?;
                let sequence: Vec<u8> = utils::decode_sequence(&encoded_sequence);
                let next: Option<usize> = row.get(3)?;
                Ok(GBZRecord { handle, edges, bwt, sequence, next })
            }
        ).optional().map_err(Error::database)
    }

    /// Returns `true` if the database stores any top-level chain links.
    pub fn has_chain_links(&mut self) -> Result<bool> {
        Ok(get_numeric_value(&mut self.get_tag, GBZBase::KEY_CHAIN_LINKS)? > 0)
    }

    fn row_to_gbz_path(row: &Row) -> rusqlite::Result<GBZPath> {
        let handle = row.get(0)?;
        let fw_start = Pos::new(row.get(1)?, row.get(2)?);
        let rev_start = Pos::new(row.get(3)?, row.get(4)?);
        let name = FullPathName {
            sample: row.get(5)?,
            contig: row.get(6)?,
            haplotype: row.get(7)?,
            fragment: row.get(8)?,
        };
        let is_indexed = row.get(9)?;
        Ok(GBZPath {
            handle,
            fw_start, rev_start,
            name,
            is_indexed,
        })
    }

    /// Returns the path with the given handle, or [`None`] if the path does not exist.
    #[deprecated(note = "Use `path` instead")]
    pub fn get_path(&mut self, handle: usize) -> Result<Option<GBZPath>> {
        self.path(handle)
    }

    /// Returns the path with the given handle, or [`None`] if the path does not exist.
    pub fn path(&mut self, handle: usize) -> Result<Option<GBZPath>> {
        self.get_path.query_row((handle,), Self::row_to_gbz_path).optional().map_err(Error::database)
    }

    /// Returns the path with the given name, or [`None`] if the path does not exist.
    ///
    /// The fragment field is assumed to be an offset in the haplotype.
    /// If the haplotype is fragmented, this returns the last fragment starting at or before the given offset.
    pub fn find_path(&mut self, name: &FullPathName) -> Result<Option<GBZPath>> {
        self.find_path.query_row(
            (&name.sample, &name.contig, name.haplotype, name.fragment),
            Self::row_to_gbz_path
        ).optional().map_err(Error::database)
    }

    /// Returns all paths with the given sample name.
    pub fn paths_for_sample(&mut self, sample_name: &str) -> Result<Vec<GBZPath>> {
        let mut result: Vec<GBZPath> = Vec::new();
        let mut rows = self.paths_for_sample.query((sample_name,))?;
        while let Some(row) = rows.next()? {
            let path = Self::row_to_gbz_path(row)?;
            result.push(path);
        }
        Ok(result)
    }

    // TODO: List of all paths that are indexed. Handle fragmented haplotypes properly.

    /// Returns the last indexed position at or before offset `path_offset` on path `path_handle`.
    ///
    /// Returns [`None`] if the path does not exist or it has not been indexed.
    pub fn indexed_position(&mut self, path_handle: usize, path_offset: usize) -> Result<Option<(usize, Pos)>> {
        self.indexed_position.query_row(
            (path_handle, path_offset),
            |row| {
                let path_offset = row.get(0)?;
                let node_handle = row.get(1)?;
                let node_offset = row.get(2)?;
                Ok((path_offset, Pos::new(node_handle, node_offset)))
            }
        ).optional().map_err(Error::database)
    }
}

//-----------------------------------------------------------------------------

// Helper types and functions for using the databases.

/// A reference to a GBZ-compatible graph.
///
/// Graph operations with a [`GBZ`] graph take an immutable reference to the graph.
/// The corresponding operations with GBZ-base using [`GraphInterface`] take a mutable reference instead.
/// This wrapper can be created on demand to encapsulate a reference to either type of graph.
pub enum GraphReference<'reference, 'graph> {
    /// A [`GBZ`] graph.
    Gbz(&'reference GBZ),
    /// A [`GraphInterface`].
    Db(&'reference mut GraphInterface<'graph>),
    /// No graph provided.
    None,
}

impl<'reference, 'graph> GraphReference<'reference, 'graph> {
    /// Returns the record for the oriented node corresponding to the given handle.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::NotFound`](crate::ErrorKind::NotFound) error if the handle does not exist in the graph.
    /// Returns an [`ErrorKind::InvalidQuery`](crate::ErrorKind::InvalidQuery) error if the graph reference is [`Self::None`].
    /// Passes through any errors from the graph implementation.
    pub fn gbz_record(&mut self, handle: usize) -> Result<GBZRecord> {
        match self {
            GraphReference::Gbz(gbz) => {
                GBZRecord::from_gbz(gbz, handle).ok_or_else(|| Error::not_found(format!("The graph does not contain handle {}", handle)))
            },
            GraphReference::Db(db) => {
                db.record(handle)?.ok_or_else(|| Error::not_found(format!("The graph does not contain handle {}", handle)))
            },
            GraphReference::None => Err(Error::invalid_query("No reference graph provided")),
        }
    }

    /// Returns the sequence corresponding to the given handle.
    ///
    /// # Errors
    ///
    /// Returns an [`ErrorKind::NotFound`](crate::ErrorKind::NotFound) error if the handle does not exist in the graph.
    /// Returns an [`ErrorKind::InvalidQuery`](crate::ErrorKind::InvalidQuery) error if the graph reference is [`Self::None`].
    /// Passes through any errors from the graph implementation.
    pub fn sequence(&mut self, handle: usize) -> Result<Vec<u8>> {
        match self {
            GraphReference::Gbz(gbz) => {
                let (node, orientation) = support::decode_node(handle);
                let sequence = gbz.sequence(node)
                    .ok_or_else(|| Error::not_found(format!("The graph does not contain handle {}", handle)))?;
                match orientation {
                    Orientation::Forward => Ok(sequence.to_vec()),
                    Orientation::Reverse => Ok(support::reverse_complement(sequence)),
                }
            },
            GraphReference::Db(db) => {
                db.record(handle)?
                    .map(|record| record.into_sequence())
                    .ok_or_else(|| Error::not_found(format!("The graph does not contain handle {}", handle)))
            },
            GraphReference::None => Err(Error::invalid_query("No reference graph provided")),
        }
    }

    /// Returns the stable graph name (pggname) for the graph.
    ///
    /// Returns an empty name if the graph reference is [`Self::None`].
    ///
    /// # Errors
    ///
    /// Returns an empty object if the corresponding GBZ tags cannot be parsed.
    /// Passes through any errors from the graph implementation.
    pub fn graph_name(&mut self) -> Result<GraphName> {
        match self {
            GraphReference::Gbz(gbz) => {
                Ok(GraphName::from_gbz(gbz))
            },
            GraphReference::Db(db) => {
                db.graph_name()
            },
            GraphReference::None => Ok(GraphName::default()),
        }
    }

    /// Returns `true` if the graph reference is [`Self::None`].
    #[inline]
    pub fn is_none(&self) -> bool {
        matches!(self, GraphReference::None)
    }
}

/// Returns the starting position of the given path in the given orientation.
///
/// Returns `(gbz::ENDMARKER, 0)` if the path is empty or does not exist.
pub fn path_start(index: &GBWT, path_id: usize, orientation: Orientation) -> Pos {
    index.start(support::encode_path(path_id, orientation)).unwrap_or(Pos::new(gbz::ENDMARKER, 0))
}

/// Type of a potential GBZ / database file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FileType {
    /// The name does not refer to anything.
    Missing,
    /// The name refers to a directory, a symbolic link, or some other non-file.
    NotFile,
    /// The type of the file is unknown.
    UnknownFile,
    /// The file is a GBZ graph.
    Gbz,
    /// The file is an unknown SQLite database.
    UnknownDatabase,
    /// The file is a known SQLite database with the given version string.
    Version(String),
}

/// Determines the type of the given file, which may be a GBZ graph or a SQLite database.
pub fn identify_file<P: AsRef<Path>>(filename: P) -> FileType {
    let metadata = fs::metadata(&filename);
    if metadata.is_err() {
        return FileType::Missing;
    }
    let metadata = metadata.unwrap();
    if !metadata.is_file() {
        return FileType::NotFile;
    }

    if GBZ::is_gbz(&filename) {
        return FileType::Gbz;
    }
    let flags = OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX;
    let connection = Connection::open_with_flags(filename, flags);
    if connection.is_err() {
        return FileType::UnknownFile;
    }
    let connection = connection.unwrap();

    let statement = connection.prepare("SELECT value FROM Tags WHERE key = 'version'");
    if statement.is_err() {
        return FileType::UnknownDatabase;
    }
    let mut statement = statement.unwrap();

    let version: rusqlite::Result<String> = statement.query_row([], |row| row.get(0));
    if version.is_err() {
        return FileType::UnknownDatabase;
    }
    FileType::Version(version.unwrap())
}

// Executes the statement, which is expected to return a single string value.
// Then returns the value.
fn get_string_value(statement: &mut Statement, key: &str) -> Result<String> {
    let result: rusqlite::Result<String> = statement.query_row(
        (key,),
        |row| row.get(0)
    );
    match result {
        Ok(value) => Ok(value),
        Err(x) => Err(Error::invalid_data(format!("Key not found: {} ({})", key, x))),
    }
}

// Executes the statement, which is expected to return a single string value.
// Then returns the value as an integer.
fn get_numeric_value(statement: &mut Statement, key: &str) -> Result<usize> {
    let value = get_string_value(statement, key)?;
    value.parse::<usize>().map_err(|x| Error::invalid_data(format!("Invalid numeric value for key {}: {}", key, x)))
}

//-----------------------------------------------------------------------------
