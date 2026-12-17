import sqlite3
from pathlib import Path

import pytest
from fastapi.testclient import TestClient


ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data" / "pilot_v2.sqlite"


@pytest.fixture()
def conn():
    connection = sqlite3.connect(DB)
    connection.row_factory = sqlite3.Row
    yield connection
    connection.close()


def resolution(conn, code, level):
    return dict(conn.execute(
        "SELECT * FROM query_resolutions WHERE pilot_code=? AND resolution_level=?", (code, level)
    ).fetchone())


def test_all_31_queries_have_four_levels(conn):
    assert conn.execute("SELECT COUNT(*) FROM pilot_queries").fetchone()[0] == 33
    assert conn.execute("SELECT COUNT(*) FROM query_resolutions").fetchone()[0] == 132


def test_every_entity_uses_sequence_md5(conn):
    rows = conn.execute(
        "SELECT n.node_id,d.sequence_dna,d.sequence_md5 FROM nodes n JOIN entity_details d USING(node_pk) WHERE n.node_type='entity'"
    ).fetchall()
    assert rows
    assert all(row["node_id"] == "ENT:" + row["sequence_md5"] for row in rows)
    assert all(row["sequence_dna"] for row in rows)


def test_core_expected_resolutions(conn):
    assert resolution(conn, "M1", "entity")["resolution_status"] == "unique"
    assert resolution(conn, "M4", "locus")["candidate_count"] == 3
    assert resolution(conn, "M6", "class")["candidate_count"] == 2
    assert resolution(conn, "S1", "entity")["candidate_count"] == 2
    assert resolution(conn, "S1", "locus")["candidate_count"] == 1
    assert resolution(conn, "N3", "entity")["candidate_count"] == 2
    assert resolution(conn, "P3", "entity")["match_type"] == "fuzzy F6"
    assert resolution(conn, "P3", "entity")["candidate_count"] == 3


def test_t3_t4_are_distinct(conn):
    sql = "SELECT n.node_id FROM query_candidates c JOIN nodes n USING(node_pk) WHERE c.pilot_code=? AND c.resolution_level='entity'"
    t3 = conn.execute(sql, ("T3",)).fetchone()[0]
    t4 = conn.execute(sql, ("T4",)).fetchone()[0]
    assert t3 != t4


def test_t6_does_not_alias_pir33519(conn):
    count = conn.execute(
        "SELECT COUNT(*) FROM aliases a JOIN alias_links al USING(alias_id) JOIN node_accessions x USING(node_pk) "
        "WHERE a.alias_text='piR-33519' AND x.accession='URS0000002D9E_9606'"
    ).fetchone()[0]
    assert count == 0


def test_resolution_status_never_contains_fuzzy(conn):
    assert conn.execute("SELECT COUNT(*) FROM query_resolutions WHERE resolution_status LIKE 'fuzzy%'").fetchone()[0] == 0


def test_aliases_unified_schema(conn):
    import csv
    aliases_tsv = DB.with_name("aliases.tsv")
    with aliases_tsv.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == [
            "alias", "node_id", "match_type", "source",
            "link_evidence", "in_scope", "target_locus_type",
        ]
        rows = list(reader)
    allowed = {"database_stated", "calculated_by_exact_sequence_match", "calculated_from_coordinates", "unverified"}
    assert all(r["link_evidence"] in allowed for r in rows)
    assert all(r["in_scope"] in {"yes", "no"} for r in rows)
    by_alias = {r["alias"]: r for r in rows}
    assert by_alias["tRF-3019a"]["match_type"] == "fuzzy F4"
    assert by_alias["tRF-3019a"]["link_evidence"] == "calculated_by_exact_sequence_match"
    assert by_alias["tDR-59:76-Ala-AGC-1"]["link_evidence"] == "unverified"
    assert by_alias["5'-tRF-Gly-GCC"]["match_type"] == "fuzzy F5"
    assert by_alias["5'-tRF-Gly-GCC"]["link_evidence"] == "database_stated"
    assert by_alias["hsa-miR-1274a"]["match_type"] == "fuzzy F3; F4"
    assert by_alias["MI0006410"]["match_type"] == "fuzzy F3"
    assert by_alias["RNU1-1"]["target_locus_type"] == "RNA, small nuclear"


def test_api_restricts_to_pilot(monkeypatch):
    monkeypatch.setenv("RNA_GRAPH_DB", str(DB))
    import app as app_module
    app_module.DB_PATH = DB
    client = TestClient(app_module.app)
    assert client.get("/api/health").status_code == 200
    response = client.get("/api/query/SNORD3A")
    assert response.status_code == 200
    payload = response.json()
    assert len(payload["nodes"]) < 20
    assert all(edge["from_node"] in {node["node_id"] for node in payload["nodes"]} for edge in payload["edges"])
    assert client.get("/api/query/not-a-pilot-query").status_code == 404

    # Arbitrary alias queries work dynamically
    for alias, exp_status in [("RNU1-2", "unique"), ("U17A", "unique"), ("NR_004430", "unique"), ("MIMAT0000076", "unique"), ("tRNA-Gly-GCC-1-2", "unique")]:
        res = client.get(f"/api/query/{alias}")
        assert res.status_code == 200
        ent = next(x for x in res.json()["resolution_by_level"] if x["resolution_level"] == "entity")
        assert ent["resolution_status"] == exp_status

    # M3 (hsa-mir-21) includes derived mature 5p/3p as context while staying entity unique
    m3 = client.get("/api/query/hsa-mir-21").json()
    m3_labels = {n["canonical_label"] for n in m3["nodes"]}
    assert "hsa-miR-21-5p" in m3_labels and "hsa-miR-21-3p" in m3_labels
    assert next(x for x in m3["resolution_by_level"] if x["resolution_level"] == "entity")["resolution_status"] == "unique"

    # P1 family is not_applicable; T5/T8 family is unique
    p1 = client.get("/api/query/piR-35953").json()
    assert next(x for x in p1["resolution_by_level"] if x["resolution_level"] == "family")["resolution_status"] == "not_applicable"
    for tq in ("tRF-17-BBSQ6KJ", "tRNA-Gly-GCC-1-1"):
        td = client.get(f"/api/query/{tq}").json()
        assert next(x for x in td["resolution_by_level"] if x["resolution_level"] == "family")["resolution_status"] == "unique"

