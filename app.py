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


@app.get("/api/query/{query_id:path}")
def query(query_id: str):
    with connect() as conn:
        query_row = conn.execute("SELECT * FROM pilot_queries WHERE query_id=?", (query_id,)).fetchone()
        if not query_row:
            raise HTTPException(404, "query_not_in_pilot")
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
        selected = {row["node_pk"] for row in candidate_rows}
        related_edges = []
        edge_ids = set()
        frontier = set(selected)
        # Follow only outgoing graph semantics. Incoming expansion from a class
        # or family would pull every other member into an unrelated query.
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
        graph_pks = set(selected)
        for edge in related_edges:
            graph_pks.update((edge["from_node_pk"], edge["to_node_pk"]))
        graph_nodes = [node_payload(conn, pk) for pk in sorted(graph_pks)]
        evidence = []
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
            evidence.extend(edge["evidence"])
        warnings = []
        for item in resolution_rows:
            if item["resolution_status"] == "ambiguous":
                warnings.append(f"{item['resolution_level']} has {item['candidate_count']} candidates.")
        class_names = {row["node_id"] for row in candidate_rows if row["resolution_level"] == "class"}
        if len(class_names) > 1:
            warnings.append("Conflicting RNA classes found in different databases; all are shown.")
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

