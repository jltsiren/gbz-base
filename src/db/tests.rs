use super::*;

use crate::{internal, utils};

use gbz::GENERIC_SAMPLE;
use gbz::{Metadata, GBWT};

use std::collections::HashSet;
use std::path::PathBuf;

//-----------------------------------------------------------------------------

fn path_by_handle(interface: &mut GraphInterface, path_handle: usize) -> Option<GBZPath> {
    let path = interface.path(path_handle);
    assert!(path.is_ok(), "Failed to get path {}: {}", path_handle, path.unwrap_err());
    path.unwrap()
}

fn existing_path_by_handle(interface: &mut GraphInterface, path_handle: usize) -> GBZPath {
    let path = path_by_handle(interface, path_handle);
    assert!(path.is_some(), "Missing path {}", path_handle);
    path.unwrap()
}

fn path_by_name(interface: &mut GraphInterface, name: &FullPathName) -> Option<GBZPath> {
    let path = interface.find_path(name);
    assert!(path.is_ok(), "Failed to get path by name: {}", path.unwrap_err());
    path.unwrap()
}

fn paths_by_sample(interface: &mut GraphInterface, sample: &str) -> Vec<GBZPath> {
    let paths = interface.paths_for_sample(sample);
    assert!(paths.is_ok(), "Failed to get paths for sample {}: {}", sample, paths.unwrap_err());
    paths.unwrap()
}

fn indexed_pos(interface: &mut GraphInterface, path_handle: usize, offset: usize) -> Option<(usize, Pos)> {
    let result = interface.indexed_position(path_handle, offset);
    assert!(result.is_ok(), "Failed to get indexed position for path {} at offset {}: {}", path_handle, offset, result.unwrap_err());
    result.unwrap()
}

fn existing_indexed_pos(interface: &mut GraphInterface, path_handle: usize, offset: usize) -> (usize, Pos) {
    let result = indexed_pos(interface, path_handle, offset);
    assert!(result.is_some(), "Missing indexed position for path {} at offset {}", path_handle, offset);
    result.unwrap()
}

//-----------------------------------------------------------------------------

fn check_header(database: &GBZBase, graph: &GBZ, chains: &Chains) {
    let metadata = graph.metadata().unwrap();
    assert_eq!(database.nodes(), graph.nodes(), "Wrong number of nodes");
    assert_eq!(database.chains(), chains.len(), "Wrong number of chains");
    assert_eq!(database.chain_links(), chains.links(), "Wrong number of chain links");
    assert_eq!(database.paths(), metadata.paths(), "Wrong number of paths");
    assert_eq!(database.samples(), metadata.samples(), "Wrong number of samples");
    assert_eq!(database.haplotypes(), metadata.haplotypes(), "Wrong number of haplotypes");
    assert_eq!(database.contigs(), metadata.contigs(), "Wrong number of contigs");
}

fn check_tags(interface: &mut GraphInterface, graph: &GBZ, chains: &Chains) {
    let gbwt: &GBWT = graph.as_ref();

    // GBWT tags.
    for (key, value) in gbwt.tags().iter() {
        let tag = interface.gbwt_tag(key);
        assert!(tag.is_ok(), "Failed to get GBWT tag: {}", tag.unwrap_err());
        let tag = tag.unwrap();
        assert!(tag.is_some(), "Missing GBWT tag {}", key);
        assert_eq!(tag.unwrap(), *value, "Wrong GBWT tag value for {}", key);
    }
    let extracted_tags = interface.gbwt_tags();
    assert!(extracted_tags.is_ok(), "Failed to get GBWT tags: {}", extracted_tags.unwrap_err());
    let extracted_tags = extracted_tags.unwrap();
    assert_eq!(extracted_tags, *gbwt.tags(), "Wrong GBWT tags from the database");

    // GBZ tags.
    for (key, value) in graph.tags().iter() {
        let tag = interface.gbz_tag(key);
        assert!(tag.is_ok(), "Failed to get GBZ tag: {}", tag.unwrap_err());
        let tag = tag.unwrap();
        assert!(tag.is_some(), "Missing GBZ tag {}", key);
        assert_eq!(tag.unwrap(), *value, "Wrong GBZ tag value for {}", key);
    }
    let extracted_tags = interface.gbz_tags();
    assert!(extracted_tags.is_ok(), "Failed to get GBZ tags: {}", extracted_tags.unwrap_err());
    let extracted_tags = extracted_tags.unwrap();
    assert_eq!(extracted_tags, *graph.tags(), "Wrong GBZ tags from the database");

    // Chain links.
    let have_chain_links = interface.has_chain_links();
    assert!(have_chain_links.is_ok(), "Failed to check for chain links: {}", have_chain_links.unwrap_err());
    let have_chain_links = have_chain_links.unwrap();
    if chains.is_empty() {
        assert!(!have_chain_links, "Database has chain links, but the graph has no chains");
    } else {
        assert!(have_chain_links, "Database does not have chain links, but the graph has chains");
    }
}

fn check_nodes(interface: &mut GraphInterface, graph: &GBZ, chains: &Chains) {
    let gbwt: &GBWT = graph.as_ref();
    let bwt: &BWT = gbwt.as_ref();

    for node_id in graph.node_iter() {
        let sequence = graph.sequence(node_id).unwrap();
        for orientation in [Orientation::Forward, Orientation::Reverse] {
            let handle = support::encode_node(node_id, orientation);
            let record = interface.record(handle);
            assert!(record.is_ok(), "Failed to get node record for handle {}: {}", handle, record.unwrap_err());
            let record = record.unwrap();
            assert!(record.is_some(), "Missing node record for handle {}", handle);
            let record = record.unwrap();

            // Handle, sequence, and link.
            assert_eq!(record.handle(), handle, "Wrong node record handle");
            if orientation == Orientation::Forward {
                assert_eq!(record.sequence(), sequence, "Wrong sequence for handle {}", handle);
            } else {
                let rc = support::reverse_complement(sequence);
                assert_eq!(record.sequence(), rc, "Wrong sequence for handle {}", handle);
            }
            assert_eq!(record.next(), chains.next(handle), "Wrong chain link for handle {}", handle);

            // Successors using the graph / iterator.
            let truth: Vec<(usize, Orientation)> = graph.successors(node_id, orientation).unwrap().collect();
            let successors: Vec<usize> = record.successors().collect();
            assert_eq!(successors.len(), truth.len(), "Wrong number of successors for handle {} using successors()", handle);
            let edges: Vec<Pos> = record.edges().collect();
            assert_eq!(edges.len(), truth.len(), "Wrong number of successors for handle {} using edges()", handle);
            for i in 0..successors.len() {
                let (truth_id, truth_orientation) = truth[i];
                let truth_handle = support::encode_node(truth_id, truth_orientation);
                assert_eq!(successors[i], truth_handle, "Wrong {}-th successor for handle {} using successors()", i, handle);
                assert_eq!(edges[i].node, truth_handle, "Wrong {}-th successor for handle {} using edges()", i, handle);
            }

            // Records: edges and BWT.
            let db_record = record.to_gbwt_record();
            let record_index = gbwt.node_to_record(handle);
            let gbwt_record = bwt.record(record_index).unwrap();
            assert_eq!(db_record.outdegree(), gbwt_record.outdegree(), "Wrong outdegree for handle {}", handle);
            for i in 0..gbwt_record.outdegree() {
                assert_eq!(db_record.successor(i), gbwt_record.successor(i), "Wrong successor {} for handle {}", i, handle);
                assert_eq!(db_record.offset(i), gbwt_record.offset(i), "Wrong offset {} for handle {}", i, handle);
            }
            assert_eq!(db_record.decompress(), gbwt_record.decompress(), "Wrong BWT for handle {}", handle);
        }
    }
}

//-----------------------------------------------------------------------------

#[test]
fn gbz_record_from_graph() {
    // Load the graph.
    let gbz_file = support::get_test_data("example.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();
    let gbwt: &GBWT = graph.as_ref();
    let bwt: &BWT = gbwt.as_ref();

    // Check records for all handles, including ones that do not exist.
    // Only check the raw data and rely on other tests for GBZRecord methods.
    for handle in 0..=gbwt.alphabet_size() {
        let record = GBZRecord::from_gbz(&graph, handle);
        let node_id = support::node_id(handle);
        if !graph.has_node(node_id) {
            assert!(record.is_none(), "Found a record for nonexistent handle {}", handle);
            continue;
        } else {
            assert!(record.is_some(), "Missing record for handle {}", handle);
        }
        let record = record.unwrap();

        // Data from the GBWT record.
        assert_eq!(record.handle, handle, "Wrong handle for handle {}", handle);
        let record_id = gbwt.node_to_record(handle);
        let (edge_bytes, bwt_bytes) = bwt.compressed_record(record_id).unwrap();
        let (edges, _) = Record::decompress_edges(edge_bytes).unwrap();
        assert_eq!(record.edges, edges, "Wrong edges for handle {}", handle);
        assert_eq!(record.bwt, bwt_bytes, "Wrong BWT for handle {}", handle);

        // Sequence.
        let sequence = graph.sequence(node_id).unwrap();
        if support::node_orientation(handle) == Orientation::Forward {
            assert_eq!(record.sequence, sequence, "Wrong sequence for handle {}", handle);
        } else {
            let rc = support::reverse_complement(sequence);
            assert_eq!(record.sequence, rc, "Wrong sequence for handle {}", handle);
        }
    }
}

#[test]
fn gbz_record_from_graph_reference() {
    let gbz = internal::load_gbz("example.gbz");
    let mut gbz_ref = GraphReference::Gbz(&gbz);
    let chains = Chains::new();
    let db_file = internal::create_gbz_base_from_graph(&gbz, &chains);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);
    let mut db_ref = GraphReference::Db(&mut interface);

    for node in gbz.node_iter() {
        for orientation in [Orientation::Forward, Orientation::Reverse] {
            let handle = support::encode_node(node, orientation);
            let true_record = GBZRecord::from_gbz(&gbz, handle).unwrap();
            let from_gbz = gbz_ref.gbz_record(handle)
                .expect(&format!("Missing GBZ record for handle {}", handle));
            assert_eq!(true_record, from_gbz, "GBZ record mismatch for handle {}", handle);
            let from_db = db_ref.gbz_record(handle)
                .expect(&format!("Missing DB record for handle {}", handle));
            assert_eq!(true_record, from_db, "DB record mismatch for handle {}", handle);

            // Also check direct sequence access.
            let true_sequence = true_record.sequence;
            let from_gbz = gbz_ref.sequence(handle)
                .expect(&format!("Missing GBZ sequence for handle {}", handle));
            assert_eq!(true_sequence, from_gbz, "GBZ sequence mismatch for handle {}", handle);
            let from_db = db_ref.sequence(handle)
                .expect(&format!("Missing DB sequence for handle {}", handle));
            assert_eq!(true_sequence, from_db, "DB sequence mismatch for handle {}", handle);
        }
    }

    drop(db_ref);
    drop(interface);
    drop(database);
    drop(gbz_ref);
    let _ = std::fs::remove_file(&db_file);
}

//-----------------------------------------------------------------------------

#[test]
fn create_from_graph() {
    // Load the graph.
    let gbz_file = support::get_test_data("example.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();
    let chains = Chains::new();

    // Create and open the database and create a graph interface.
    let db_file = internal::create_gbz_base_from_graph(&graph, &chains);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Check header, tags, and nodes.
    check_header(&database, &graph, &chains);
    check_tags(&mut interface, &graph, &chains);
    check_nodes(&mut interface, &graph, &chains);

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

#[test]
fn create_from_file() {
    // Load the graph.
    let gbz_file = support::get_test_data("example.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();
    // GBZ-base creation from files finds the chains if a chain file is not provided.
    let chains = algorithms::find_chains(&graph);

    // Create and open the database and create a graph interface.
    let db_file = internal::create_gbz_base_from_files(&gbz_file, None);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Check header, tags, and nodes.
    check_header(&database, &graph, &chains);
    check_tags(&mut interface, &graph, &chains);
    check_nodes(&mut interface, &graph, &chains);

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

#[test]
fn large_test_case() {
    // Load the graph.
    let gbz_file = utils::get_test_data("micb-kir3dl1.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();
    let chains_file = utils::get_test_data("micb-kir3dl1.chains");
    let chains = serialize::load_from(&chains_file).unwrap();

    // Create and open the database and create a graph interface.
    let db_file = internal::create_gbz_base_from_graph(&graph, &chains);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Check header, tags, and nodes.
    check_header(&database, &graph, &chains);
    check_tags(&mut interface, &graph, &chains);
    check_nodes(&mut interface, &graph, &chains);

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

//-----------------------------------------------------------------------------

// TODO: handle empty paths
#[test]
fn get_path() {
    // Load the graph.
    let gbz_file = support::get_test_data("example.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();
    let chains = Chains::new();

    // Create and open the database and create a graph interface.
    let db_file = internal::create_gbz_base_from_graph(&graph, &chains);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Check all fields except `is_indexed` for all paths. Also check that the
    // path can be found by its metadata.
    let gbwt: &GBWT = graph.as_ref();
    let metadata: &Metadata = gbwt.metadata().unwrap();
    for path_handle in 0..database.paths() {
        let path = existing_path_by_handle(&mut interface, path_handle);

        assert_eq!(path.handle, path_handle, "Wrong path handle");
        let fw_start = gbwt.start(support::encode_path(path_handle, Orientation::Forward)).unwrap();
        assert_eq!(path.fw_start, fw_start, "Wrong forward start position for path {}", path_handle);
        let rev_start = gbwt.start(support::encode_path(path_handle, Orientation::Reverse)).unwrap();
        assert_eq!(path.rev_start, rev_start, "Wrong reverse start position for path {}", path_handle);

        let path_name = metadata.path(path_handle).unwrap();
        let sample_name = metadata.sample(path_name.sample()).unwrap();
        assert_eq!(path.name.sample, sample_name, "Wrong sample name for path {}", path_handle);
        let contig_name = metadata.contig(path_name.contig()).unwrap();
        assert_eq!(path.name.contig, contig_name, "Wrong contig name for path {}", path_handle);
        assert_eq!(path.name.haplotype, path_name.phase(), "Wrong haplotype number for path {}", path_handle);
        assert_eq!(path.name.fragment, path_name.fragment(), "Wrong fragment number for path {}", path_handle);

        let found_path = path_by_name(&mut interface, &path.name);
        assert!(found_path.is_some(), "Could not find path {} by name", path_handle);
        let found_path = found_path.unwrap();
        assert_eq!(found_path, path, "Wrong path found by name for path {}", path_handle);

        // Now we know that `path` is correct, so we can use it to check `GBZPath` creation from a GBZ graph.
        let with_id = GBZPath::with_id(&graph, path_handle);
        assert!(with_id.is_some(), "Could not create GBZPath {} from GBZ using id", path_handle);
        let mut with_id = with_id.unwrap();
        with_id.is_indexed = path.is_indexed;
        assert_eq!(with_id, path, "Wrong GBZPath {} created from GBZ using id", path_handle);

        // And again, but using the path name.
        let with_name = GBZPath::with_name(&graph, &path.name);
        assert!(with_name.is_some(), "Could not create GBZPath {} from GBZ using name", path.name);
        let mut with_name = with_name.unwrap();
        with_name.is_indexed = path.is_indexed;
        assert_eq!(with_name, path, "Wrong GBZPath {} created from GBZ using name", path.name);
    }

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

#[test]
fn paths_for_sample() {
    // Load the graph.
    let gbz_file = support::get_test_data("example.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();
    let chains = Chains::new();

    // Create and open the database and create a graph interface.
    let db_file = internal::create_gbz_base_from_graph(&graph, &chains);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Check that we get correct paths for each existing sample name.
    let metadata = graph.metadata().unwrap();
    for sample_id in 0..metadata.samples() {
        let path_handles: Vec<usize> = metadata.path_iter().enumerate()
            .filter(|(_, path_name)| path_name.sample() == sample_id)
            .map(|(path_id, _)| path_id)
            .collect();
        let sample_name = metadata.sample(sample_id).unwrap();
        let paths = paths_by_sample(&mut interface, sample_name);
        assert_eq!(paths.len(), path_handles.len(), "Wrong number of paths for sample {}", sample_name);
        for (index, path_handle) in path_handles.iter().enumerate() {
            assert_eq!(*path_handle, paths[index].handle, "Wrong {}-th path handle for sample {}", index, sample_name);
        }
    }

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

#[test]
fn nonexistent_paths() {
    // Create and open the database and create a graph interface.
    let gbz_file = support::get_test_data("example.gbz");
    let db_file = internal::create_gbz_base_from_files(&gbz_file, None);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Paths by handle.
    let by_handle = path_by_handle(&mut interface, database.paths());
    assert!(by_handle.is_none(), "Found a nonexistent path by handle");

    // Paths by name.
    let path_name = FullPathName::reference("fake", "path");
    let by_metadata = path_by_name(&mut interface, &path_name);
    assert!(by_metadata.is_none(), "Found a nonexistent path by name");

    // Paths by sample name.
    let by_sample = paths_by_sample(&mut interface, "fake");
    assert!(by_sample.is_empty(), "Found nonexistent paths by sample name");

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

//-----------------------------------------------------------------------------

fn visited_positions(gbwt: &GBWT, path_handle: usize) -> HashSet<Pos> {
    let encoded = support::encode_path(path_handle, Orientation::Forward);
    let mut curr = gbwt.start(encoded);
    let mut result = HashSet::new();
    while let Some(p) = curr {
        result.insert(p);
        curr = gbwt.forward(p);
    }
    result
}

fn check_indexed_positions(gbz_file: &PathBuf, chains_file: Option<&PathBuf>, ref_samples: Vec<String>) {
    let graph: GBZ = serialize::load_from(gbz_file).unwrap();
    let chains = if let Some(chains_file) = chains_file {
        serialize::load_from(chains_file).unwrap()
    } else {
        Chains::new()
    };

    // Create and open the database and create a graph interface.
    let db_file = internal::create_gbz_base_from_graph(&graph, &chains);
    let database = internal::open_gbz_base(&db_file);
    let mut interface = internal::create_graph_interface(&database);

    // Check that paths corresponding to the reference samples have been indexed.
    let mut offsets: Vec<usize> = (0..20).collect();
    let past_the_end = 1000000;
    offsets.push(past_the_end); // This is past the end in all test cases.
    let gbwt: &GBWT = graph.as_ref();
    for path_handle in 0..database.paths() {
        let path = existing_path_by_handle(&mut interface, path_handle);
        if path.is_indexed {
            assert!(ref_samples.contains(&path.name.sample), "Path {} with sample name {} is not indexed", path_handle, path.name.sample);
            let mut previous = 0;
            let visited = visited_positions(gbwt, path_handle);
            for &offset in offsets.iter() {
                let (indexed, pos) = existing_indexed_pos(&mut interface, path_handle, offset);
                assert!(indexed <= offset, "Indexed position {} is after query position {} for path {}", indexed, offset, path_handle);
                assert!(indexed >= previous, "Indexed position {} is before the previous position {} for path {}", indexed, previous, path_handle);
                previous = indexed;
                assert!(visited.contains(&pos), "Path {} does not visit indexed position ({}, {}) at offset {}", path_handle, pos.node, pos.offset, indexed);
            }
        } else {
            assert!(!ref_samples.contains(&path.name.sample), "Path {} with sample name {} is indexed", path_handle, path.name.sample);
            let result = indexed_pos(&mut interface, path_handle, past_the_end);
            assert!(result.is_none(), "Found indexed position for non-indeded path {}", path_handle);
            continue;
        }
    }

    let nonexistent = indexed_pos(&mut interface, database.paths(), past_the_end);
    assert!(nonexistent.is_none(), "Found indexed position for nonexistent path");

    drop(interface);
    drop(database);
    let _ = std::fs::remove_file(&db_file);
}

#[test]
fn index_generic_paths() {
    let gbz_file = support::get_test_data("example.gbz");
    let chains_file = None;
    let ref_samples = vec![String::from(GENERIC_SAMPLE)];
    check_indexed_positions(&gbz_file, chains_file, ref_samples);
}

#[test]
fn index_reference_paths() {
    let gbz_file = utils::get_test_data("micb-kir3dl1.gbz");
    let chains_file = Some(utils::get_test_data("micb-kir3dl1.chains"));
    let ref_samples = vec![String::from("GRCh38"), String::from("CHM13")];
    check_indexed_positions(&gbz_file, chains_file.as_ref(), ref_samples);
}

//-----------------------------------------------------------------------------

// Helper functions for GAF-base tests.

#[cfg(feature = "gaf-base")]
fn check_gaf_base(db: &GAFBase, nodes: usize, alignments: usize, rows: usize, bidirectional_gbwt: bool) {
    assert_eq!(db.nodes(), nodes, "Wrong number of nodes in GAF-base database");
    assert_eq!(db.alignments(), alignments, "Wrong number of alignments in GAF-base database");
    assert_eq!(db.blocks(), rows, "Wrong number of blocks in GAF-base database");
    assert_eq!(db.bidirectional_gbwt(), bidirectional_gbwt, "Wrong GBWT bidirectionality in GAF-base database");
}

#[cfg(feature = "gaf-base")]
fn check_gaf_base_tags(db: &GAFBase, name_tags: usize) {
    let tags = db.tags();
    let expected_tags = 5 + name_tags; // version, nodes, alignments, bidirectional, params
    assert_eq!(tags.len(), expected_tags, "Wrong number of tags in GAF-base database");
    if name_tags > 0 {
        let graph_name = GraphName::from_tags(&tags);
        assert!(graph_name.is_ok(), "Failed to parse GraphName from GAF-base tags: {}", graph_name.unwrap_err());
        let graph_name = graph_name.unwrap();
        assert!(graph_name.name().is_some(), "Missing graph name in GAF-base tags");
    }
}

//-----------------------------------------------------------------------------

// Tests for GAF-base.

#[cfg(feature = "gaf-base")]
const UNIDIRECTIONAL_NODES: usize = 2291;
#[cfg(feature = "gaf-base")]
const BIDIRECTIONAL_NODES: usize = 2324;
#[cfg(feature = "gaf-base")]
const ALIGNMENTS: usize = 12439;
#[cfg(feature = "gaf-base")]
const BLOCKS: usize = 14; // 1000 reads/block, with unaligned reads as a separate block.

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_empty() {
    let db_file = internal::create_gaf_base("empty.gaf", "empty.gbwt");
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, 0, 0, 0, true);
    check_gaf_base_tags(&db, 0);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_plain_unidirectional() {
    let db_file = internal::create_gaf_base("micb-kir3dl1_HG003.gaf", "micb-kir3dl1_HG003.gbwt");
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_plain_bidirectional() {
    let db_file = internal::create_gaf_base("micb-kir3dl1_HG003.gaf", "bidirectional.gbwt");
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, BIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, true);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_gz_unidirectional() {
    let db_file = internal::create_gaf_base("micb-kir3dl1_HG003.gaf.gz", "micb-kir3dl1_HG003.gbwt");
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_gz_bidirectional() {
    let db_file = internal::create_gaf_base("micb-kir3dl1_HG003.gaf.gz", "bidirectional.gbwt");
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, BIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, true);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_build_gbwt() {
    // Lower the buffer size to make the test non-trivial to avoid allocating large buffers.
    let mut params = GAFBaseParams::default();
    params.gbwt_buffer_size = 10000;

    let db_file = internal::create_gaf_base_with_params(
        "micb-kir3dl1_HG003.gaf", "",
        GraphReference::None, &params
    );
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_no_quality() {
    let mut params = GAFBaseParams::default();
    params.store_quality_strings = false;

    let db_file = internal::create_gaf_base_with_params(
        "micb-kir3dl1_HG003.gaf", "micb-kir3dl1_HG003.gbwt",
        GraphReference::None, &params
    );
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_no_optional() {
    let mut params = GAFBaseParams::default();
    params.store_optional_fields = false;

    let db_file = internal::create_gaf_base_with_params(
        "micb-kir3dl1_HG003.gaf", "micb-kir3dl1_HG003.gbwt",
        GraphReference::None, &params
    );
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_ref_free() {
    let gbz_file = utils::get_test_data("micb-kir3dl1.gbz");
    let graph: GBZ = serialize::load_from(&gbz_file).unwrap();

    let db_file = internal::create_gaf_base_with_params(
        "micb-kir3dl1_HG003.gaf", "micb-kir3dl1_HG003.gbwt",
        GraphReference::Gbz(&graph), &GAFBaseParams::default()
    );
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
}

#[cfg(feature = "gaf-base")]
#[test]
fn gaf_base_ref_free_db() {
    let gbz_file = utils::get_test_data("micb-kir3dl1.gbz");
    let gbz_base_file = internal::create_gbz_base_from_files(&gbz_file, None);
    let gbz_base = internal::open_gbz_base(&gbz_base_file);
    let mut interface = internal::create_graph_interface(&gbz_base);

    let db_file = internal::create_gaf_base_with_params(
        "micb-kir3dl1_HG003.gaf", "micb-kir3dl1_HG003.gbwt",
        GraphReference::Db(&mut interface), &GAFBaseParams::default()
    );
    let db = internal::open_gaf_base(&db_file);
    check_gaf_base(&db, UNIDIRECTIONAL_NODES, ALIGNMENTS, BLOCKS, false);
    check_gaf_base_tags(&db, 1);

    drop(db);
    let _ = std::fs::remove_file(&db_file);
    drop(interface);
    drop(gbz_base);
    let _ = std::fs::remove_file(&gbz_base_file);
}

fn path_to_file_uri(path: &std::path::Path, query: &str) -> String {
    let path_str = path.to_string_lossy().replace('\\', "/");
    if path_str.starts_with('/') {
        format!("file:{}?{}", path_str, query)
    } else {
        format!("file:/{}?{}", path_str, query)
    }
}

#[test]
fn gbz_base_uri_and_pragma() {
    let gbz_file = gbz::support::get_test_data("example.gbz");
    let db_file = internal::create_gbz_base_from_files(&gbz_file, None);

    let uri = path_to_file_uri(&db_file, "mode=ro");
    let database = GBZBase::open(std::path::Path::new(&uri)).expect("Failed to open GBZBase with file URI");
    assert!(
        database.execute_pragma("PRAGMA mmap_size = 67108864; PRAGMA cache_size = -8192;").is_ok(),
        "Failed to execute pragma on GBZBase"
    );

    let cache_size: i64 = database
        .connection
        .query_row("PRAGMA cache_size;", [], |row| row.get(0))
        .expect("Failed to query PRAGMA cache_size");
    assert_eq!(cache_size, -8192, "PRAGMA cache_size did not take effect");

    let mmap_size: i64 = database
        .connection
        .query_row("PRAGMA mmap_size;", [], |row| row.get(0))
        .expect("Failed to query PRAGMA mmap_size");
    assert_eq!(mmap_size, 67108864, "PRAGMA mmap_size did not take effect");

    drop(database);
    let _ = std::fs::remove_file(&db_file);

    #[cfg(feature = "gaf-base")]
    {
        let gaf_db_file = internal::create_gaf_base("empty.gaf", "empty.gbwt");
        let gaf_uri = path_to_file_uri(&gaf_db_file, "mode=ro");
        let gaf_db = GAFBase::open(std::path::Path::new(&gaf_uri)).expect("Failed to open GAFBase with file URI");
        assert!(
            gaf_db.execute_pragma("PRAGMA mmap_size = 67108864; PRAGMA cache_size = -8192;").is_ok(),
            "Failed to execute pragma on GAFBase"
        );
        let gaf_cache_size: i64 = gaf_db
            .connection
            .query_row("PRAGMA cache_size;", [], |row| row.get(0))
            .expect("Failed to query PRAGMA cache_size on GAFBase");
        assert_eq!(gaf_cache_size, -8192, "PRAGMA cache_size did not take effect on GAFBase");
        drop(gaf_db);
        let _ = std::fs::remove_file(&gaf_db_file);
    }
}

//-----------------------------------------------------------------------------

