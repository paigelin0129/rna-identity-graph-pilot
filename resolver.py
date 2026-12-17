#!/usr/bin/env python3
"""Shared deterministic query resolver for build_v2.py and app.py."""

from __future__ import annotations

import re
import sqlite3

LEVELS = ("entity", "locus", "family", "class")


def _lookup_aliases(conn: sqlite3.Connection, query_id: str):
    rows = conn.execute(
        "SELECT DISTINCT n.node_pk, n.node_id, n.node_type, al.match_type "
        "FROM aliases a "
        "JOIN alias_links al USING(alias_id) "
        "JOIN nodes n USING(node_pk) "
        "WHERE a.alias_text=? AND al.link_evidence!='unverified' AND al.in_scope='yes'",
        (query_id,),
    ).fetchall()
    if rows:
        return rows, None

    # F2 fallback: strip trailing -001 / -002 suffix on piRNA / gene records
    stripped = re.sub(r"-\d{3}$", "", query_id)
    if stripped != query_id:
        rows = conn.execute(
            "SELECT DISTINCT n.node_pk, n.node_id, n.node_type, al.match_type "
            "FROM aliases a "
            "JOIN alias_links al USING(alias_id) "
            "JOIN nodes n USING(node_pk) "
            "WHERE a.alias_text=? AND al.link_evidence!='unverified' AND al.in_scope='yes'",
            (stripped,),
        ).fetchall()
        if rows:
            return rows, "fuzzy F2"

    return [], None


def resolve_query(conn: sqlite3.Connection, query_id: str):
    """Resolve an arbitrary RNA name/alias across entity, locus, family, and class."""
    direct, override_match = _lookup_aliases(conn, query_id)
    # Appendix A: exact match takes precedence; only use fuzzy rules if no exact match exists.
    if not override_match:
        exact_rows = [row for row in direct if row[3] == "exact"]
        if exact_rows:
            direct = exact_rows
    result = {level: {} for level in LEVELS}
    match_types = {override_match} if override_match else {row[3] for row in direct}

    for pk, node_id, node_type, _ in direct:
        result[node_type][pk] = (node_id, True, f"{query_id} -> alias -> {node_id}")

    direct_entities = [row for row in direct if row[2] == "entity"]
    entity_pks = [row[0] for row in direct_entities]

    if entity_pks:
        placeholders = ",".join("?" for _ in entity_pks)
        parents = conn.execute(
            f"SELECT DISTINCT n.node_pk, n.node_id, "
            f"MAX(CASE WHEN ev.source_name LIKE 'miRBase%' THEN 1 ELSE 0 END) "
            f"FROM edges e JOIN nodes n ON n.node_pk=e.to_node_pk "
            f"LEFT JOIN edge_evidence ev USING(edge_id) "
            f"WHERE e.from_node_pk IN ({placeholders}) AND e.edge_type='derived_from' "
            f"AND n.node_type='entity' "
            f"GROUP BY n.node_pk, n.node_id",
            entity_pks,
        ).fetchall()
        parent_pks = [row[0] for row in parents]

        direct_classes = conn.execute(
            f"SELECT COUNT(DISTINCT e.to_node_pk) FROM edges e "
            f"JOIN nodes n ON n.node_pk=e.to_node_pk "
            f"WHERE e.from_node_pk IN ({placeholders}) "
            f"AND e.edge_type IN ('member_of','associated_with_class') "
            f"AND n.node_type='class'",
            entity_pks,
        ).fetchone()[0]
        primary_parent_pks = [row[0] for row in parents if row[2]]
        locus_parent_pks = primary_parent_pks if direct_classes == 1 and primary_parent_pks else parent_pks

        # Direct gene/alias locus takes precedence; otherwise use parent/precursor
        # loci when present; only fall back to the direct entity locus.
        # Descriptive tRF names (fuzzy F5, e.g. T3') do not resolve to loci.
        is_f5_only = match_types == {"fuzzy F5"}
        if not result["locus"] and not is_f5_only:
            locus_sources = locus_parent_pks or entity_pks
            placeholders2 = ",".join("?" for _ in locus_sources)
            loci = conn.execute(
                f"SELECT DISTINCT n.node_pk, n.node_id FROM edges e "
                f"JOIN nodes n ON n.node_pk=e.to_node_pk "
                f"WHERE e.from_node_pk IN ({placeholders2}) "
                f"AND e.edge_type='located_at' AND n.node_type='locus'",
                locus_sources,
            ).fetchall()
            for pk, node_id in loci:
                source = "parent/precursor" if locus_parent_pks else "entity"
                result["locus"][pk] = (node_id, False, f"{query_id} -> {source} -located_at-> {node_id}")

        classes = conn.execute(
            f"SELECT DISTINCT n.node_pk, n.node_id FROM edges e "
            f"JOIN nodes n ON n.node_pk=e.to_node_pk "
            f"WHERE e.from_node_pk IN ({placeholders}) "
            f"AND e.edge_type IN ('member_of','associated_with_class') "
            f"AND n.node_type='class'",
            entity_pks,
        ).fetchall()
        for pk, node_id in classes:
            result["class"].setdefault(pk, (node_id, False, f"{query_id} -> class -> {node_id}"))

        is_trf_or_trna = any(
            nid in {"CLASS:tRF", "CLASS:tRNA"} for _, nid in classes
        )
        family_sources = entity_pks + parent_pks
        if family_sources and not result["family"]:
            placeholders3 = ",".join("?" for _ in family_sources)
            families = conn.execute(
                f"SELECT DISTINCT n.node_pk, n.node_id FROM edges e "
                f"JOIN nodes n ON n.node_pk=e.to_node_pk "
                f"WHERE e.from_node_pk IN ({placeholders3}) "
                f"AND e.edge_type='member_of' AND n.node_type='family'",
                family_sources,
            ).fetchall()
            for pk, node_id in families:
                # For tRNA / tRF queries, RF00005 is the generic Rfam tRNA family
                # and should not make anticodon families ambiguous.
                if is_trf_or_trna and node_id == "RF00005":
                    continue
                result["family"].setdefault(pk, (node_id, False, f"{query_id} -> member_of -> {node_id}"))

    # Descriptive tRF name (e.g. 5'-tRF-Gly-GCC, T3') matched directly to a family:
    # add class CLASS:tRF if not already present, and leave locus as not_applicable.
    if not direct_entities and result["family"]:
        trf_cls = conn.execute("SELECT node_pk, node_id FROM nodes WHERE node_id='CLASS:tRF'").fetchone()
        if trf_cls:
            result["class"].setdefault(trf_cls[0], (trf_cls[1], False, f"{query_id} -> class -> {trf_cls[1]}"))

    # If a direct locus matched (e.g. gene symbol RNU1-2), also attach its entities/class/family
    if not direct_entities and result["locus"] and not result["family"]:
        locus_pks = list(result["locus"].keys())
        ph = ",".join("?" for _ in locus_pks)
        ents = conn.execute(
            f"SELECT DISTINCT n.node_pk, n.node_id FROM edges e JOIN nodes n ON n.node_pk=e.from_node_pk "
            f"WHERE e.to_node_pk IN ({ph}) AND e.edge_type='located_at' AND n.node_type='entity'",
            locus_pks,
        ).fetchall()
        for pk, node_id in ents:
            result["entity"].setdefault(pk, (node_id, False, f"{query_id} -> locus -> {node_id}"))
        if ents:
            ent_pks = [pk for pk, _ in ents]
            ph_e = ",".join("?" for _ in ent_pks)
            for pk, nid in conn.execute(
                f"SELECT DISTINCT n.node_pk, n.node_id FROM edges e JOIN nodes n ON n.node_pk=e.to_node_pk "
                f"WHERE e.from_node_pk IN ({ph_e}) AND e.edge_type='member_of' AND n.node_type='family'",
                ent_pks,
            ).fetchall():
                result["family"].setdefault(pk, (nid, False, f"{query_id} -> member_of -> {nid}"))
            for pk, nid in conn.execute(
                f"SELECT DISTINCT n.node_pk, n.node_id FROM edges e JOIN nodes n ON n.node_pk=e.to_node_pk "
                f"WHERE e.from_node_pk IN ({ph_e}) AND e.edge_type IN ('member_of','associated_with_class') AND n.node_type='class'",
                ent_pks,
            ).fetchall():
                result["class"].setdefault(pk, (nid, False, f"{query_id} -> class -> {nid}"))

    match_type = "exact" if "exact" in match_types else "; ".join(sorted(match_types)) or "exact"

    class_ids = {nid for _, (nid, _, _) in result["class"].items()}
    is_pure_pirna = class_ids == {"CLASS:piRNA"}
    is_descriptive_trf = match_types == {"fuzzy F5"} and any(
        nid.startswith("FAMILY:tRNA:") for _, (nid, _, _) in result["family"].items()
    )

    resolutions = {}
    for level in LEVELS:
        count = len(result[level])
        if level == "family" and count == 0 and is_pure_pirna:
            status = "not_applicable"
        elif level == "locus" and count == 0 and is_descriptive_trf:
            status = "not_applicable"
        else:
            status = "unmappable" if count == 0 else "unique" if count == 1 else "ambiguous"
        resolutions[level] = {
            "resolution_level": level,
            "resolution_status": status,
            "match_type": match_type,
            "candidate_count": count,
        }

    return result, resolutions, match_type
