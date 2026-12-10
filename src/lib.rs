//! # GBZ-base and GAF-base: pangenome file formats using SQLite databases.
//!
//! # GBZ-base
//!
//! This is a prototype for storing a GBZ graph in a SQLite database.
//! It is intended for interactive applications that need immediate access to the graph.
//! In such applications, the overhead from loading the GBZ graph into memory can be significant (e.g. 20 seconds for a human graph).
//! As long as the application needs only a fraction of the entire graph (e.g. 1 Mbp context in a human graph), using the database is faster than loading the graph.
//! This assumes that the database is stored on a local SSD.
//!
//! The prototype builds on the [`gbz`] crate.
//!
//! See [`GBZBase`], [`GraphInterface`], and [`Subgraph`] for the database interface.
//! See [`GBZPath`] and [`GBZRecord`] for the related structures.
//!
//! ### Basic concepts
//!
//! Nodes are accessed by handles, which are [`gbz::GBWT`] node identifiers.
//! A handle encodes both the identifier of the node in the underlying graph and its orientation.
//! Each node record corresponds to a row in table `Nodes`, with the handle as its primary key.
//!
//! Paths are accessed by handles, which are path identifiers in the original graph.
//! Each path record corresponds to a row in table `Paths`, with the handle as its primary key.
//! The record contains information for both orientations of the path.
//!
//! Paths can be indexed for random access, which can be useful for e.g. finding a graph region by its reference coordinates.
//! Indexing is based on storing the sequence offset and the GBWT position at the start of a node once every ~1000 bp.
//! The indexed positions are stored in table `ReferenceIndex`.
//! By default, only generic paths (sample name `_gbwt_ref`) and reference paths (sample name listed in GBWT tag `reference_samples`) are indexed.
//! The database can become excessively large if all paths are indexed.
//!
//! # GAF-base
//!
//! This is a prototype for an SQLite-based file format for sequence alignments to a pangenome graph.
//! It is mostly compatible with the GAF format.
//! Target paths are stored as a GBWT index in table `Nodes`, which is similar to the table in GBZ-base.
//!
//! The default GAF-base is reference-based and requires the corresponding GBZ graph or GBZ-base for decoding the alignments.
//! It is also possible to build a reference-free GAF-base that stores the node sequences in table `Nodes`.
//!
//! Alignment metadata is stored in table `Alignments`.
//! Each row in the table corresponds to a block of alignments, which are assumed to be close in the graph.
//! The metadata is stored space-efficiently using column-based compression.
//!
//! `Alignment` table is indexed by (minimum handle, maximum handle) in the target paths.
//! Given a query subgraph, we want to find blocks where the interval overlaps with the subgraph.
//! These blocks must then be decompressed, as they may contain alignments to the subgraph.
//!
//! GAF-base support is enabled by default with the `gaf-base` Cargo feature.
//! Build with `default-features = false` to disable it (e.g. on Windows, where `htscodecs-wrapper` is not currently supported).
//!
#![cfg_attr(feature = "gaf-base", doc = "See [`GAFBase`], [`GAFBaseInterface`], and [`ReadSet`] for the database interface.")]
#![cfg_attr(feature = "gaf-base", doc = "See [`alignment`], [`Alignment`], and [`AlignmentBlock`] for more details.")]
#![cfg_attr(not(feature = "gaf-base"), doc = "Enable the `gaf-base` feature to include `GAFBase`, `GAFBaseInterface`, `ReadSet`, `alignment`, `Alignment`, and `AlignmentBlock`.")]
//!
//! # Error handling
//!
//! Fallible operations in this crate return an [`Error`], which combines a message with an [`ErrorKind`].
//! The kind tells apart failures that need different responses, such as a database error and a query
//! that exceeded a safety limit.
//! See the [`error`] module for details.

#[cfg(feature = "gaf-base")]
pub mod alignment;
pub mod db;
pub mod error;
pub mod formats;
#[cfg(feature = "gaf-base")]
pub mod gaf_base_interface;
#[cfg(feature = "gaf-base")]
pub mod gaf_sort;
pub mod path_index;
#[cfg(feature = "gaf-base")]
pub mod read_set;
pub mod subgraph;
pub mod utils;

// Shared utility functions for tests.
#[cfg(test)]
pub(crate) mod internal;

#[cfg(feature = "gaf-base")]
pub use alignment::{Alignment, AlignmentBlock};
#[cfg(feature = "gaf-base")]
pub use alignment::mapping::{Difference, Mapping};
pub use db::{GBZBase, GBZPath, GBZRecord, GraphInterface, GraphReference};
#[cfg(feature = "gaf-base")]
pub use db::{GAFBase, GAFBaseParams};
pub use error::{Error, ErrorKind, Result};
#[cfg(feature = "gaf-base")]
pub use gaf_base_interface::{GAFBaseInterface, GAFBaseIter};
pub use path_index::PathIndex;
#[cfg(feature = "gaf-base")]
pub use read_set::{ReadSet, AlignmentOutput};
pub use subgraph::{CigarOp, HaplotypeWalk, Subgraph};
pub use subgraph::query::{SubgraphQuery, AlignmentMode, DistanceMode, HaplotypeOutput, SnarlOutput};
