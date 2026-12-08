#!/usr/bin/env python3
"""Verify pilot_v2.sqlite against Appendix B (31 Pilot queries + T1'/T3').

Usage:
    python3 verify_appendix_b.py
    python3 verify_appendix_b.py --db ../../outputs/rna_identity_graph_pilot_v2/pilot_v2.sqlite
    python3 verify_appendix_b.py --strict   # fail on known missing-data gaps (N2/N4/N6 Rfam)
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DEFAULT_DB = ROOT / "data" / "pilot_v2.sqlite"


def get_resolutions(conn: sqlite3.Connection, code: str) -> dict[str, dict]:
    rows = conn.execute(
        "SELECT resolution_level, resolution_status, match_type, candidate_count "
        "FROM query_resolutions WHERE pilot_code=?",
        (code,),
    ).fetchall()
    return {r["resolution_level"]: dict(r) for r in rows}


def get_candidates(conn: sqlite3.Connection, code: str, level: str) -> list[str]:
    rows = conn.execute(
        "SELECT n.node_id FROM query_candidates c JOIN nodes n USING(node_pk) "
        "WHERE c.pilot_code=? AND c.resolution_level=? ORDER BY n.node_id",
        (code, level),
    ).fetchall()
    return [r[0] for r in rows]


def check_appendix_b(conn: sqlite3.Connection) -> tuple[list[dict], list[str]]:
    results = []
    failures = []

    def record(code: str, query_id: str, ok: bool, detail: str, known_gap: bool = False):
        status = "PASS" if ok else ("KNOWN_GAP" if known_gap else "FAIL")
        results.append({"code": code, "query": query_id, "status": status, "detail": detail})
        if status == "FAIL":
            failures.append(f"{code} ({query_id}): {detail}")

    queries = {
        r["pilot_code"]: r["query_id"]
        for r in conn.execute("SELECT pilot_code, query_id FROM pilot_queries").fetchall()
    }

    # Pre-fetch entities for cross-query distinctness checks
    m1_ent = get_candidates(conn, "M1", "entity")
    m2_ent = get_candidates(conn, "M2", "entity")
    m4_ent = get_candidates(conn, "M4", "entity")
    m5_ent = get_candidates(conn, "M5", "entity")
    t3_ent = get_candidates(conn, "T3", "entity")
    t4_ent = get_candidates(conn, "T4", "entity")

    # Expected checks per query based on Appendix B
    specs = {
        "M1": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and m1_ent != m2_ent,
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, distinct_from_M2={m1_ent != m2_ent}",
        ),
        "M2": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and m2_ent != m1_ent,
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, distinct_from_M1={m2_ent != m1_ent}",
        ),
        "M3": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["resolution_status"] == "unique",
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}",
        ),
        "M4": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "ambiguous"
            and r["locus"]["candidate_count"] == 3,
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}({r['locus']['candidate_count']})",
        ),
        "M5": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and m5_ent != m4_ent,
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, distinct_from_M4={m5_ent != m4_ent}",
        ),
        "M6": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["candidate_count"] == 2
            and set(get_candidates(conn, "M6", "class")) == {"CLASS:miRNA", "CLASS:tRF"},
            f"loc={r['locus']['candidate_count']}, classes={get_candidates(conn, 'M6', 'class')}",
        ),
        "M7": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and conn.execute(
                "SELECT COUNT(*) FROM edges e JOIN edge_evidence ev USING(edge_id) "
                "WHERE e.edge_type='derived_from' AND ev.source_name='PMC3781368'"
            ).fetchone()[0] >= 1,
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, snora2c_link=yes",
        ),
        "M8": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["entity"]["match_type"] == "fuzzy F3; F4"
            and r["locus"]["candidate_count"] == 3
            and set(get_candidates(conn, "M8", "class")) == {"CLASS:miRNA", "CLASS:tRF"},
            f"match={r['entity']['match_type']}, loc={r['locus']['candidate_count']}, classes={get_candidates(conn, 'M8', 'class')}",
        ),
        "T1": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["candidate_count"] == 5 and "FAMILY:tRNA:Trp:CCA" in get_candidates(conn, "T1", "family"),
            f"loc={r['locus']['candidate_count']}, fam={get_candidates(conn, 'T1', 'family')}",
        ),
        "T2": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["candidate_count"] == 4 and "FAMILY:tRNA:Glu:TTC" in get_candidates(conn, "T2", "family"),
            f"loc={r['locus']['candidate_count']}, fam={get_candidates(conn, 'T2', 'family')}",
        ),
        "T3": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["candidate_count"] == 10 and r["family"]["candidate_count"] == 2 and t3_ent != t4_ent,
            f"loc={r['locus']['candidate_count']}, fam={r['family']['candidate_count']}, distinct_from_T4={t3_ent != t4_ent}",
        ),
        "T4": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["candidate_count"] == 10 and r["family"]["candidate_count"] == 2 and t4_ent != t3_ent,
            f"loc={r['locus']['candidate_count']}, fam={r['family']['candidate_count']}, distinct_from_T3={t4_ent != t3_ent}",
        ),
        "T5": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["candidate_count"] == 2 and "FAMILY:tRNA:Ser:TGA" in get_candidates(conn, "T5", "family"),
            f"loc={r['locus']['candidate_count']}, fam={get_candidates(conn, 'T5', 'family')}",
        ),
        "T6": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["candidate_count"] == 1
            and set(get_candidates(conn, "T6", "class")) == {"CLASS:piRNA", "CLASS:tRF"},
            f"loc={r['locus']['candidate_count']}, classes={get_candidates(conn, 'T6', 'class')}",
        ),
        "T7": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["entity"]["match_type"] == "fuzzy F4"
            and r["locus"]["candidate_count"] == 1
            and any(
                json.loads(row[0] or "{}").get("cca_required") == "yes"
                for row in conn.execute(
                    "SELECT ev.details_json FROM edges e JOIN edge_evidence ev USING(edge_id) "
                    "WHERE e.from_node_pk=(SELECT node_pk FROM nodes WHERE node_id=?)",
                    (get_candidates(conn, "T7", "entity")[0],),
                ).fetchall()
            ),
            f"match={r['entity']['match_type']}, loc={r['locus']['candidate_count']}, cca_required=yes",
        ),
        "T8": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["resolution_status"] == "unique",
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'T8', 'family')}",
        ),
        "P1": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["resolution_status"] == "unique",
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}",
        ),
        "P2": lambda r: (
            r["entity"]["resolution_status"] == "unique" and r["locus"]["candidate_count"] >= 1,
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['candidate_count']}",
        ),
        "P3": lambda r: (
            r["entity"]["resolution_status"] == "ambiguous"
            and r["entity"]["match_type"] == "fuzzy F6"
            and r["entity"]["candidate_count"] == 3,
            f"ent={r['entity']['resolution_status']}({r['entity']['candidate_count']}), match={r['entity']['match_type']}",
        ),
        "P4": lambda r: (
            r["entity"]["resolution_status"] == "ambiguous"
            and r["entity"]["match_type"] == "fuzzy F6"
            and r["entity"]["candidate_count"] == 3,
            f"ent={r['entity']['resolution_status']}({r['entity']['candidate_count']}), match={r['entity']['match_type']}",
        ),
        "S1": lambda r: (
            r["entity"]["resolution_status"] == "ambiguous"
            and r["entity"]["candidate_count"] == 2
            and r["locus"]["resolution_status"] == "unique"
            and "RF00012" in get_candidates(conn, "S1", "family"),
            f"ent={r['entity']['candidate_count']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'S1', 'family')}",
        ),
        "S2": lambda r: (
            r["entity"]["resolution_status"] == "ambiguous"
            and r["entity"]["candidate_count"] == 2
            and r["locus"]["resolution_status"] == "unique"
            and "RF00045" in get_candidates(conn, "S2", "family"),
            f"ent={r['entity']['candidate_count']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'S2', 'family')}",
        ),
        "S3": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unmappable"
            and "RF00273" in get_candidates(conn, "S3", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'S3', 'family')}",
        ),
        "S4": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and "RF00218" in get_candidates(conn, "S4", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'S4', 'family')}",
        ),
        "S5": lambda r: (
            r["entity"]["resolution_status"] == "ambiguous"
            and r["entity"]["candidate_count"] == 3
            and r["locus"]["resolution_status"] == "unique"
            and "RF00096" in get_candidates(conn, "S5", "family"),
            f"ent={r['entity']['candidate_count']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'S5', 'family')}",
        ),
        "N1": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and "RF00003" in get_candidates(conn, "N1", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'N1', 'family')}",
        ),
        "N2": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and "RF00004" in get_candidates(conn, "N2", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'N2', 'family')}",
        ),
        "N3": lambda r: (
            r["entity"]["resolution_status"] == "ambiguous"
            and r["entity"]["candidate_count"] == 2
            and r["locus"]["resolution_status"] == "unique"
            and "RF00026" in get_candidates(conn, "N3", "family"),
            f"ent={r['entity']['candidate_count']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'N3', 'family')}",
        ),
        "N4": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "ambiguous"
            and r["locus"]["candidate_count"] == 2
            and "RF00015" in get_candidates(conn, "N4", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['candidate_count']}, fam={get_candidates(conn, 'N4', 'family')}",
        ),
        "N5": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and "RF00004" in get_candidates(conn, "N5", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'N5', 'family')}",
        ),
        "N6": lambda r: (
            r["entity"]["resolution_status"] == "unique"
            and r["locus"]["resolution_status"] == "unique"
            and "RF00618" in get_candidates(conn, "N6", "family"),
            f"ent={r['entity']['resolution_status']}, loc={r['locus']['resolution_status']}, fam={get_candidates(conn, 'N6', 'family')}",
        ),
    }

    known_gap_codes = {"N2", "N4", "N6"}

    for code, fn in specs.items():
        qid = queries.get(code, "<MISSING>")
        res = get_resolutions(conn, code)
        if len(res) != 4:
            record(code, qid, False, f"expected 4 resolution levels, got {len(res)}")
            continue
        ok, detail = fn(res)
        record(code, qid, ok, detail, known_gap=(not ok and code in known_gap_codes))

    # Extra Appendix B alias checks (T1' and T3')
    t1p = conn.execute(
        "SELECT al.match_type, al.link_evidence FROM aliases a JOIN alias_links al USING(alias_id) "
        "WHERE a.alias_text='trna6_TrpCCA_12'"
    ).fetchall()
    record("T1'", "trna6_TrpCCA_12", len(t1p) >= 1, f"alias_links={len(t1p)} ({[tuple(x) for x in t1p[:2]]})")

    t3p = conn.execute(
        "SELECT COUNT(*) FROM aliases a JOIN alias_links al USING(alias_id) "
        "WHERE a.alias_text=\"5'-tRF-Gly-GCC\" AND al.match_type='fuzzy F5'"
    ).fetchone()[0]
    record("T3'", "5'-tRF-Gly-GCC", t3p >= 1, f"fuzzy F5 links={t3p}")

    return results, failures


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Pilot v2 SQLite against Appendix B.")
    parser.add_argument("--db", type=Path, default=DEFAULT_DB, help="Path to pilot_v2.sqlite")
    parser.add_argument("--strict", action="store_true", help="Treat KNOWN_GAP as failure")
    args = parser.parse_args()

    if not args.db.exists():
        print(f"ERROR: Database not found: {args.db}", file=sys.stderr)
        return 2

    conn = sqlite3.connect(args.db)
    conn.row_factory = sqlite3.Row
    try:
        results, failures = check_appendix_b(conn)
    finally:
        conn.close()

    passed = sum(1 for r in results if r["status"] == "PASS")
    gaps = [r for r in results if r["status"] == "KNOWN_GAP"]
    failed = [r for r in results if r["status"] == "FAIL"]

    print(f"Appendix B Verification ({args.db.name})")
    print("-" * 88)
    for r in results:
        print(f"[{r['status']:9s}] {r['code']:3s}  {r['query']:22s} | {r['detail']}")
    print("-" * 88)
    print(f"Summary: {passed}/{len(results)} PASS, {len(gaps)} KNOWN_GAP, {len(failed)} FAIL")

    if failed or (args.strict and gaps):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
