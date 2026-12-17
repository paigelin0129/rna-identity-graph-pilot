#!/usr/bin/env python3
"""Local FastAPI application for the RNA identity-graph Pilot."""

from __future__ import annotations

import json
import os
import sqlite3
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from resolver import LEVELS, resolve_query


ROOT = Path(__file__).resolve().parent
DEFAULT_DB = ROOT / "data" / "pilot_v2.sqlite"
DB_PATH = Path(os.environ.get("RNA_GRAPH_DB", DEFAULT_DB))
STATIC = ROOT / "static"

app = FastAPI(title="RNA Identity Graph Pilot", version="2.0")
app.mount("/static", StaticFiles(directory=STATIC), name="static")


def connect():
    if not DB_PATH.exists():
        raise HTTPException(503, f"Pilot database not found: {DB_PATH}")
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    return conn


def rows(cursor):
    return [dict(row) for row in cursor.fetchall()]


@app.get("/")
def index():
    return FileResponse(STATIC / "index.html")


@app.get("/rules")
def rules():
    return FileResponse(STATIC / "rules.html")


@app.get("/api/health")
def health():
    with connect() as conn:
        return {
            "status": "ok",
            "database": str(DB_PATH),
            "queries": conn.execute("SELECT COUNT(*) FROM pilot_queries").fetchone()[0],
            "nodes": conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0],
            "edges": conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0],
        }


@app.get("/api/releases")
def releases():
    with connect() as conn:
        return rows(conn.execute("SELECT * FROM graph_releases ORDER BY created_at DESC"))


@app.get("/api/pilot/queries")
def pilot_queries():
    with connect() as conn:
        return rows(conn.execute(
            "SELECT pilot_code,query_id,expected_rna_class,test_case FROM pilot_queries ORDER BY pilot_code"
        ))


@app.get("/api/aliases/suggest")
def suggest_aliases(q: str = "", limit: int = 20):
    term = q.strip()
    with connect() as conn:
        if not term:
            return rows(conn.execute(
                "SELECT DISTINCT a.alias_text FROM aliases a "
                "JOIN alias_links al USING(alias_id) "
                "WHERE al.link_evidence!='unverified' AND al.in_scope='yes' "
                "ORDER BY a.alias_text LIMIT ?",
                (limit,),
            ))
        return rows(conn.execute(
            "SELECT DISTINCT a.alias_text FROM aliases a "
            "JOIN alias_links al USING(alias_id) "
            "WHERE a.alias_text LIKE ? AND al.link_evidence!='unverified' AND al.in_scope='yes' "
            "ORDER BY CASE WHEN a.alias_text=? THEN 0 WHEN a.alias_text LIKE ? THEN 1 ELSE 2 END, a.alias_text "
            "LIMIT ?",
            (f"%{term}%", term, f"{term}%", limit),
        ))


def node_payload(conn, node_pk):
    node = dict(conn.execute("SELECT * FROM nodes WHERE node_pk=?", (node_pk,)).fetchone())
    details = {}
    table = {
        "entity": "entity_details", "locus": "locus_details",
        "family": "family_details", "class": "class_details",
    }[node["node_type"]]
    detail = conn.execute(f"SELECT * FROM {table} WHERE node_pk=?", (node_pk,)).fetchone()
    if detail:
        details = {key: value for key, value in dict(detail).items() if key != "node_pk"}
    accessions = rows(conn.execute(
        "SELECT namespace,accession,source_name,source_version FROM node_accessions WHERE node_pk=? ORDER BY namespace,accession",
        (node_pk,),
    ))
    aliases = rows(conn.execute(
        "SELECT a.alias_text,al.match_type,al.source_name,al.source_version,al.link_evidence,al.in_scope,al.target_locus_type "
        "FROM alias_links al JOIN aliases a USING(alias_id) WHERE al.node_pk=? ORDER BY a.alias_text",
        (node_pk,),
    ))
    return {**node, "details": details, "accessions": accessions, "aliases": aliases}


@app.get("/api/nodes/{node_id:path}")
def get_node(node_id: str):
    with connect() as conn:
        found = conn.execute("SELECT node_pk FROM nodes WHERE node_id=?", (node_id,)).fetchone()
        if not found:
            raise HTTPException(404, "node_not_found")
        return node_payload(conn, found[0])


def _load_pilot_or_dynamic(conn, query_id: str):
    query_row = conn.execute("SELECT * FROM pilot_queries WHERE query_id=?", (query_id,)).fetchone()
    if query_row:
        query_row = dict(query_row)
        resolution_rows = rows(conn.execute(
            "SELECT resolution_level,resolution_status,match_type,candidate_count "
            "FROM query_resolutions WHERE pilot_code=? "
            "ORDER BY CASE resolution_level WHEN 'entity' THEN 1 WHEN 'locus' THEN 2 WHEN 'family' THEN 3 ELSE 4 END",
            (query_row["pilot_code"],),
        ))
        candidate_rows = rows(conn.execute(
            "SELECT c.resolution_level,c.direct_match,c.path,n.node_pk,n.node_id,n.node_type,n.canonical_label "
            "FROM query_candidates c JOIN nodes n USING(node_pk) WHERE c.pilot_code=?",
            (query_row["pilot_code"],),
        ))
        return query_row, resolution_rows, candidate_rows

    # Dynamic query for arbitrary name or alias
    cand_map, res_map, _ = resolve_query(conn, query_id)
    if all(len(cand_map[lvl]) == 0 for lvl in LEVELS):
        raise HTTPException(404, "query_not_found")

    release_row = conn.execute(
        "SELECT release_id FROM graph_releases ORDER BY created_at DESC LIMIT 1"
    ).fetchone()
    query_row = {
        "pilot_code": "CUSTOM",
        "query_id": query_id,
        "expected_rna_class": None,
        "test_case": "arbitrary alias lookup",
        "release_id": release_row[0] if release_row else "pilot_v2",
    }
    resolution_rows = [res_map[lvl] for lvl in LEVELS]
    candidate_rows = []
    for lvl in LEVELS:
        for pk, (node_id, direct, path) in cand_map[lvl].items():
            node = conn.execute(
                "SELECT node_pk, node_id, node_type, canonical_label FROM nodes WHERE node_pk=?",
                (pk,),
            ).fetchone()
            if node:
                candidate_rows.append({
                    "resolution_level": lvl,
                    "direct_match": int(direct),
                    "path": path,
                    "node_pk": node["node_pk"],
                    "node_id": node["node_id"],
                    "node_type": node["node_type"],
                    "canonical_label": node["canonical_label"],
                })
    return query_row, resolution_rows, candidate_rows


@app.get("/api/query/{query_id:path}")
def query(query_id: str):
    with connect() as conn:
        query_row, resolution_rows, candidate_rows = _load_pilot_or_dynamic(conn, query_id)
        selected = {row["node_pk"] for row in candidate_rows}
        related_edges = []
        edge_ids = set()
        frontier = set(selected)

        # Follow outgoing graph semantics (2 hops)
        for depth in range(2):
            if not frontier:
                break
            placeholders = ",".join("?" for _ in frontier)
            batch = rows(conn.execute(
                f"SELECT e.edge_id,e.edge_type,e.from_node_pk,e.to_node_pk,f.node_id AS from_node,"
                f"t.node_id AS to_node,t.node_type AS to_node_type "
                f"FROM edges e JOIN nodes f ON f.node_pk=e.from_node_pk JOIN nodes t ON t.node_pk=e.to_node_pk "
                f"WHERE e.from_node_pk IN ({placeholders})",
                tuple(frontier),
            ))
            next_frontier = set()
            for edge in batch:
                if edge["edge_id"] not in edge_ids:
                    edge_ids.add(edge["edge_id"])
                    related_edges.append(edge)
                if depth == 0 and edge["to_node_type"] in {"entity", "family"}:
                    next_frontier.add(edge["to_node_pk"])
            frontier = next_frontier

        # Also include reverse derived_from edges (products derived from a precursor/parent entity)
        # and reverse subsequence_of edges pointing to selected entities, as context nodes.
        selected_entities = {row["node_pk"] for row in candidate_rows if row["node_type"] == "entity"}
        if selected_entities:
            ph_ent = ",".join("?" for _ in selected_entities)
            rev_batch = rows(conn.execute(
                f"SELECT e.edge_id,e.edge_type,e.from_node_pk,e.to_node_pk,f.node_id AS from_node,"
                f"t.node_id AS to_node,t.node_type AS to_node_type "
                f"FROM edges e JOIN nodes f ON f.node_pk=e.from_node_pk JOIN nodes t ON t.node_pk=e.to_node_pk "
                f"WHERE e.to_node_pk IN ({ph_ent}) AND e.edge_type IN ('derived_from','subsequence_of')",
                tuple(selected_entities),
            ))
            for edge in rev_batch:
                if edge["edge_id"] not in edge_ids:
                    edge_ids.add(edge["edge_id"])
                    related_edges.append(edge)

        # Also include incoming contains / overlaps / subsequence_of between nodes already in the graph
        graph_pks = set(selected)
        for edge in related_edges:
            graph_pks.update((edge["from_node_pk"], edge["to_node_pk"]))
        if graph_pks:
            ph_all = ",".join("?" for _ in graph_pks)
            same_level = rows(conn.execute(
                f"SELECT e.edge_id,e.edge_type,e.from_node_pk,e.to_node_pk,f.node_id AS from_node,"
                f"t.node_id AS to_node,t.node_type AS to_node_type "
                f"FROM edges e JOIN nodes f ON f.node_pk=e.from_node_pk JOIN nodes t ON t.node_pk=e.to_node_pk "
                f"WHERE e.edge_type IN ('contains','overlaps','subsequence_of') "
                f"AND e.from_node_pk IN ({ph_all}) AND e.to_node_pk IN ({ph_all})",
                tuple(graph_pks) + tuple(graph_pks),
            ))
            for edge in same_level:
                if edge["edge_id"] not in edge_ids:
                    edge_ids.add(edge["edge_id"])
                    related_edges.append(edge)

        graph_nodes = [node_payload(conn, pk) for pk in sorted(graph_pks)]
        for edge in related_edges:
            edge["evidence"] = rows(conn.execute(
                "SELECT evidence_type,source_name,source_version,source_record,details_json "
                "FROM edge_evidence WHERE edge_id=?", (edge["edge_id"],)
            ))
            for item in edge["evidence"]:
                try:
                    item["details"] = json.loads(item.pop("details_json") or "{}")
                except json.JSONDecodeError:
                    item["details"] = {}

        warnings = []
        for item in resolution_rows:
            if item["resolution_status"] == "ambiguous":
                warnings.append(f"{item['resolution_level']} has {item['candidate_count']} candidates.")
        class_names = {row["node_id"] for row in candidate_rows if row["resolution_level"] == "class"}
        if len(class_names) > 1:
            warnings.append("Conflicting RNA classes found in different databases; all are shown.")
        if query_row.get("pilot_code") == "T3'":
            warnings.append("5'-tRF matched loosely (includes 5'-half).")

        # Enrich resolution summary notes for tRNA family hierarchy & parent sequence/gene split
        family_ids = [r["node_id"] for r in candidate_rows if r["resolution_level"] == "family"]
        aa_families = sorted({
            e["to_node"] for e in related_edges
            if e["edge_type"] == "member_of" and e["to_node"].startswith("FAMILY:tRNA:") and e["to_node"].count(":") == 2
        })
        has_rf00005 = any(n["node_id"] == "RF00005" for n in graph_nodes)
        parent_seqs = {
            e["to_node"] for e in related_edges
            if e["edge_type"] == "derived_from" and e["from_node_pk"] in selected_entities
        }
        locus_count = next((r["candidate_count"] for r in resolution_rows if r["resolution_level"] == "locus"), 0)
        for item in resolution_rows:
            lvl = item["resolution_level"]
            if lvl == "family":
                notes = []
                if aa_families:
                    aa_names = ", ".join(x.replace("FAMILY:tRNA:", "tRNA:") for x in aa_families)
                    notes.append(f"amino acid: {aa_names} ({'unique' if len(aa_families) == 1 else 'ambiguous'})")
                if has_rf00005 and any(f.startswith("FAMILY:tRNA:") for f in family_ids):
                    notes.append("Rfam RF00005 shown as context")
                if notes:
                    item["summary"] = " · ".join(notes)
            elif lvl == "locus" and parent_seqs and locus_count:
                item["summary"] = f"{len(parent_seqs)} parent seq{'s' if len(parent_seqs) != 1 else ''} · {locus_count} parent gene loc{'i' if locus_count != 1 else 'us'}"

        release = dict(conn.execute("SELECT * FROM graph_releases WHERE release_id=?", (query_row["release_id"],)).fetchone())
        return {
            "query": query_row,
            "release": release,
            "resolution_by_level": resolution_rows,
            "candidates": candidate_rows,
            "nodes": graph_nodes,
            "edges": related_edges,
            "warnings": warnings,
        }
