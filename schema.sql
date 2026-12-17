PRAGMA foreign_keys = ON;

CREATE TABLE graph_releases (
    release_id TEXT PRIMARY KEY,
    created_at TEXT NOT NULL,
    assembly TEXT NOT NULL,
    description TEXT NOT NULL
);

CREATE TABLE source_files (
    source_file_id INTEGER PRIMARY KEY,
    release_id TEXT NOT NULL REFERENCES graph_releases(release_id),
    source_name TEXT NOT NULL,
    source_version TEXT NOT NULL,
    path TEXT NOT NULL,
    sha256 TEXT,
    notes TEXT,
    UNIQUE(release_id, source_name, path)
);

CREATE TABLE nodes (
    node_pk INTEGER PRIMARY KEY,
    node_id TEXT NOT NULL UNIQUE,
    node_type TEXT NOT NULL CHECK(node_type IN ('entity','locus','family','class')),
    canonical_label TEXT,
    created_release TEXT NOT NULL REFERENCES graph_releases(release_id)
);

CREATE TABLE entity_details (
    node_pk INTEGER PRIMARY KEY REFERENCES nodes(node_pk) ON DELETE CASCADE,
    sequence_dna TEXT NOT NULL UNIQUE,
    sequence_md5 TEXT NOT NULL UNIQUE,
    length_nt INTEGER NOT NULL CHECK(length_nt > 0)
);

CREATE TABLE locus_details (
    node_pk INTEGER PRIMARY KEY REFERENCES nodes(node_pk) ON DELETE CASCADE,
    assembly TEXT NOT NULL,
    chromosome TEXT NOT NULL,
    start INTEGER NOT NULL,
    end INTEGER NOT NULL,
    strand TEXT NOT NULL CHECK(strand IN ('+','-','.')),
    CHECK(start >= 0 AND end > start),
    UNIQUE(assembly, chromosome, start, end, strand)
);

CREATE TABLE family_details (
    node_pk INTEGER PRIMARY KEY REFERENCES nodes(node_pk) ON DELETE CASCADE,
    namespace TEXT NOT NULL,
    accession TEXT NOT NULL,
    family_name TEXT,
    UNIQUE(namespace, accession)
);

CREATE TABLE class_details (
    node_pk INTEGER PRIMARY KEY REFERENCES nodes(node_pk) ON DELETE CASCADE,
    class_name TEXT NOT NULL UNIQUE
);

CREATE TABLE node_accessions (
    accession_id INTEGER PRIMARY KEY,
    node_pk INTEGER NOT NULL REFERENCES nodes(node_pk) ON DELETE CASCADE,
    namespace TEXT NOT NULL,
    accession TEXT NOT NULL,
    source_name TEXT NOT NULL,
    source_version TEXT NOT NULL,
    UNIQUE(node_pk, namespace, accession, source_version)
);

CREATE TABLE aliases (
    alias_id INTEGER PRIMARY KEY,
    alias_text TEXT NOT NULL,
    case_sensitive INTEGER NOT NULL DEFAULT 1 CHECK(case_sensitive IN (0,1)),
    UNIQUE(alias_text, case_sensitive)
);

CREATE TABLE alias_links (
    alias_link_id INTEGER PRIMARY KEY,
    alias_id INTEGER NOT NULL REFERENCES aliases(alias_id) ON DELETE CASCADE,
    node_pk INTEGER NOT NULL REFERENCES nodes(node_pk) ON DELETE CASCADE,
    match_type TEXT NOT NULL,
    source_name TEXT NOT NULL,
    source_version TEXT NOT NULL,
    link_evidence TEXT NOT NULL CHECK(link_evidence IN (
        'database_stated','calculated_by_exact_sequence_match','calculated_from_coordinates','unverified'
    )),
    in_scope TEXT NOT NULL DEFAULT 'yes' CHECK(in_scope IN ('yes','no')),
    target_locus_type TEXT NOT NULL DEFAULT '',
    UNIQUE(alias_id, node_pk, match_type, source_name, source_version)
);

CREATE TABLE edges (
    edge_id INTEGER PRIMARY KEY,
    from_node_pk INTEGER NOT NULL REFERENCES nodes(node_pk) ON DELETE CASCADE,
    edge_type TEXT NOT NULL CHECK(edge_type IN (
        'located_at','derived_from','overlaps','contains','subsequence_of',
        'member_of','contained_in','associated_with_class'
    )),
    to_node_pk INTEGER NOT NULL REFERENCES nodes(node_pk) ON DELETE CASCADE,
    created_release TEXT NOT NULL REFERENCES graph_releases(release_id),
    UNIQUE(from_node_pk, edge_type, to_node_pk)
);

CREATE TABLE edge_evidence (
    evidence_id INTEGER PRIMARY KEY,
    edge_id INTEGER NOT NULL REFERENCES edges(edge_id) ON DELETE CASCADE,
    evidence_type TEXT NOT NULL,
    source_name TEXT NOT NULL,
    source_version TEXT NOT NULL,
    source_record TEXT,
    details_json TEXT,
    UNIQUE(edge_id, evidence_type, source_name, source_version, source_record)
);

CREATE TABLE pilot_queries (
    pilot_code TEXT PRIMARY KEY,
    query_id TEXT NOT NULL UNIQUE,
    expected_rna_class TEXT,
    test_case TEXT,
    release_id TEXT NOT NULL REFERENCES graph_releases(release_id)
);

CREATE TABLE query_resolutions (
    pilot_code TEXT NOT NULL REFERENCES pilot_queries(pilot_code) ON DELETE CASCADE,
    resolution_level TEXT NOT NULL CHECK(resolution_level IN ('entity','locus','family','class')),
    resolution_status TEXT NOT NULL CHECK(resolution_status IN (
        'unique','ambiguous','unmappable','not_applicable'
    )),
    match_type TEXT NOT NULL,
    candidate_count INTEGER NOT NULL CHECK(candidate_count >= 0),
    PRIMARY KEY(pilot_code, resolution_level)
);

CREATE TABLE query_candidates (
    pilot_code TEXT NOT NULL REFERENCES pilot_queries(pilot_code) ON DELETE CASCADE,
    resolution_level TEXT NOT NULL,
    node_pk INTEGER NOT NULL REFERENCES nodes(node_pk) ON DELETE CASCADE,
    direct_match INTEGER NOT NULL DEFAULT 0 CHECK(direct_match IN (0,1)),
    path TEXT NOT NULL,
    PRIMARY KEY(pilot_code, resolution_level, node_pk),
    FOREIGN KEY(pilot_code, resolution_level)
        REFERENCES query_resolutions(pilot_code, resolution_level) ON DELETE CASCADE
);

CREATE INDEX idx_nodes_type ON nodes(node_type);
CREATE INDEX idx_alias_text ON aliases(alias_text);
CREATE INDEX idx_alias_links_node ON alias_links(node_pk);
CREATE INDEX idx_edges_from ON edges(from_node_pk, edge_type);
CREATE INDEX idx_edges_to ON edges(to_node_pk, edge_type);
CREATE INDEX idx_accessions_value ON node_accessions(accession);

