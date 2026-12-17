#!/usr/bin/env python3
"""Build the versioned SQLite RNA identity-graph Pilot.

The proven miRNA/tRF parser is executed as a legacy staging adapter. Its rows
are then normalized into the v2 schema, supplemented with the remaining Pilot
queries, and resolved through the graph. Historical outputs are never changed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import tempfile
import urllib.request
from collections import defaultdict, deque
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path


from resolver import LEVELS, resolve_query

RELEASE_ID = "pilot_v2"
ASSEMBLY = "GRCh38"
URS_RE = re.compile(r"URS[0-9A-F]{10}(?:_9606)?")
EXTRA_QUERY_URS = {
    "P3": ["URS00004560AA_9606", "URS000014BA55_9606", "URS000051E212_9606"],
    "P4": ["URS00005B9FD8_9606", "URS000015DAC3_9606", "URS00003A672F_9606"],
    "N3": ["URS000035C796_9606", "URS00001EC8D7_9606"],
}
S5_DIRECT = {"URS00021EDA78_9606", "URS000069D3EA_9606", "URS000075D637_9606"}


def norm(sequence: str) -> str:
    value = re.sub(r"\s+", "", sequence).upper().replace("U", "T")
    if not value or re.search(r"[^ACGTN]", value):
        raise ValueError(f"Invalid normalized sequence: {value[:40]!r}")
    return value


def entity_id(sequence: str) -> str:
    return "ENT:" + hashlib.md5(norm(sequence).encode("ascii")).hexdigest()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def normalize_urs(value: str) -> str:
    value = value.split("_")[0]
    return value + "_9606"


def urs_values(text: str):
    return [normalize_urs(item) for item in URS_RE.findall(text or "")]


def prepare_selected(source: Path, destination: Path):
    rows = list(read_tsv(source))
    fields = list(rows[0])
    for row in rows:
        if row["pilot_code"] == "T6":
            row["synonyms_or_linked_ids"] = "piR-36743; piR-hsa-28877"
    write_tsv(destination, fields, rows)
    return rows


def fetch_rnacentral_record(urs: str, cache_dir: Path):
    bare = urs.split("_")[0]
    cache = cache_dir / f"{bare}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    url = f"https://rnacentral.org/api/v1/rna/{bare}"
    request = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "rna-identity-pilot/2"})
    with urllib.request.urlopen(request, timeout=45) as response:
        data = json.load(response)
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return data


def fetch_records(urs_set, cache_dir: Path):
    result = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        pending = {pool.submit(fetch_rnacentral_record, urs, cache_dir): urs for urs in sorted(urs_set)}
        for future in as_completed(pending):
            urs = pending[future]
            try:
                result[urs] = future.result()
            except Exception as exc:
                raise RuntimeError(f"RNAcentral API failed for {urs}: {exc}") from exc
    return result


def parse_mapping(path: Path):
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 6:
                yield {
                    "urs": normalize_urs(fields[0]), "database": fields[1],
                    "accession": fields[2], "taxon": fields[3],
                    "rna_type": fields[4], "name": fields[5],
                }


def parse_bed(path: Path, target_urs):
    rows = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            urs = fields[3]
            if urs in target_urs:
                rows[urs].append({
                    "chromosome": fields[0], "start": int(fields[1]), "end": int(fields[2]),
                    "strand": fields[5] if fields[5] in {"+", "-"} else ".",
                    "rna_type": fields[-2] if len(fields) >= 14 else "",
                    "source": fields[-1] if len(fields) >= 14 else "RNAcentral r28 BED",
                })
    return rows


def parse_gtf_genes(path: Path, names, ensembl_ids=()):
    result = defaultdict(list)
    by_ensg = defaultdict(list)
    wanted_names = set(names)
    wanted_ensg = {e.split(".")[0] for e in ensembl_ids if e}
    pattern = re.compile(r'(\w+) "([^"]*)"')
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(pattern.findall(fields[8]))
            name = attrs.get("gene_name", "")
            gid = attrs.get("gene_id", "")
            gid_base = gid.split(".")[0]
            rec = {
                "chromosome": fields[0], "start": int(fields[3]) - 1,
                "end": int(fields[4]), "strand": fields[6],
                "gene_id": gid, "gene_name": name,
                "gene_type": attrs.get("gene_type", ""),
            }
            if name in wanted_names:
                result[name].append(rec)
            if gid_base in wanted_ensg:
                by_ensg[gid_base].append(rec)
    return result, by_ensg


def class_name(text: str):
    value = text.lower()
    for name in ("mirna", "trf", "pirna", "snorna", "snrna", "trna"):
        if name in value:
            return {"mirna": "miRNA", "trf": "tRF", "pirna": "piRNA",
                    "snorna": "snoRNA", "snrna": "snRNA", "trna": "tRNA"}[name]
    return None


def accession_namespace(value: str):
    if value.startswith("URS"): return "RNAcentral"
    if value.startswith(("MIMAT", "MI")): return "miRBase"
    if value.startswith("RF"): return "Rfam"
    if value.startswith(("piR", "DQ")): return "piRBase"
    if value.startswith("tRF"): return "MINTbase"
    if value.startswith("HGNC:"): return "HGNC"
    if value.startswith("ENSG"): return "GENCODE"
    return "external"


class Store:
    def __init__(self, conn: sqlite3.Connection):
        self.conn = conn
        self.node_pk = {}
        self.entity_by_sequence = {}

    def node(self, node_id, node_type, label=""):
        self.conn.execute(
            "INSERT OR IGNORE INTO nodes(node_id,node_type,canonical_label,created_release) VALUES(?,?,?,?)",
            (node_id, node_type, label, RELEASE_ID),
        )
        if label:
            self.conn.execute(
                "UPDATE nodes SET canonical_label=COALESCE(NULLIF(canonical_label,''),?) WHERE node_id=?",
                (label, node_id),
            )
        pk = self.conn.execute("SELECT node_pk FROM nodes WHERE node_id=?", (node_id,)).fetchone()[0]
        self.node_pk[node_id] = pk
        return pk

    def entity(self, sequence, label=""):
        sequence = norm(sequence)
        node_id = entity_id(sequence)
        pk = self.node(node_id, "entity", label)
        md5 = node_id.split(":", 1)[1]
        existing = self.conn.execute("SELECT sequence_dna FROM entity_details WHERE sequence_md5=?", (md5,)).fetchone()
        if existing and existing[0] != sequence:
            raise ValueError(f"MD5 collision detected for {node_id}")
        self.conn.execute(
            "INSERT OR IGNORE INTO entity_details(node_pk,sequence_dna,sequence_md5,length_nt) VALUES(?,?,?,?)",
            (pk, sequence, md5, len(sequence)),
        )
        self.entity_by_sequence[sequence] = node_id
        return node_id

    def accession(self, node_id, accession, source, version):
        if not accession:
            return
        self.conn.execute(
            "INSERT OR IGNORE INTO node_accessions(node_pk,namespace,accession,source_name,source_version) VALUES(?,?,?,?,?)",
            (self.node_pk[node_id], accession_namespace(accession), accession, source, version),
        )

    def alias(self, alias, node_id, match_type, source, version, evidence="database_stated",
              in_scope="yes", target_locus_type=""):
        if not alias:
            return
        self.conn.execute("INSERT OR IGNORE INTO aliases(alias_text,case_sensitive) VALUES(?,1)", (alias,))
        alias_id = self.conn.execute(
            "SELECT alias_id FROM aliases WHERE alias_text=? AND case_sensitive=1", (alias,)
        ).fetchone()[0]
        self.conn.execute(
            "INSERT OR IGNORE INTO alias_links("
            "alias_id,node_pk,match_type,source_name,source_version,link_evidence,in_scope,target_locus_type"
            ") VALUES(?,?,?,?,?,?,?,?)",
            (alias_id, self.node_pk[node_id], match_type, source, version,
             evidence, in_scope, target_locus_type or ""),
        )

    def edge(self, start, edge_type, end, evidence_type, source, version, record="", details=None):
        self.conn.execute(
            "INSERT OR IGNORE INTO edges(from_node_pk,edge_type,to_node_pk,created_release) VALUES(?,?,?,?)",
            (self.node_pk[start], edge_type, self.node_pk[end], RELEASE_ID),
        )
        edge_id = self.conn.execute(
            "SELECT edge_id FROM edges WHERE from_node_pk=? AND edge_type=? AND to_node_pk=?",
            (self.node_pk[start], edge_type, self.node_pk[end]),
        ).fetchone()[0]
        self.conn.execute(
            "INSERT OR IGNORE INTO edge_evidence(edge_id,evidence_type,source_name,source_version,source_record,details_json) VALUES(?,?,?,?,?,?)",
            (edge_id, evidence_type, source, version, record, json.dumps(details or {}, sort_keys=True)),
        )


def normalize_legacy_alias(alias: str, raw_match: str, source: str):
    if alias == "tDR-59:76-Ala-AGC-1" or source == "selected_ids.tsv":
        if alias in {"MIMAT0005927", "MI0006410"}:
            return "fuzzy F3", "database_stated", source
        return "exact", "unverified", source
    if alias in {"MIMAT0005927", "MI0006410"}:
        return "fuzzy F3", "database_stated", source
    if alias == "hsa-miR-1274a":
        return "fuzzy F3; F4", "calculated_by_exact_sequence_match", source
    if alias == "tRF-3019a":
        return "fuzzy F4", "calculated_by_exact_sequence_match", "PMC13277126 / sequence TCCCCAGTACCTCCACCA"
    if alias == "trna6_TrpCCA_12":
        return "exact", "calculated_by_exact_sequence_match", source
    if alias == "5'-tRF-Gly-GCC" or raw_match == "family_fuzzy":
        return "fuzzy F5", "database_stated", source
    if raw_match in {"sequence_bridge", "fuzzy F4"}:
        return "fuzzy F4", "calculated_by_exact_sequence_match", source
    if raw_match == "historical_name_sequence_only":
        return "fuzzy F3", "database_stated", source
    return raw_match or "exact", "database_stated", source


def load_legacy(store: Store, legacy_dir: Path):
    old_to_new = {}
    node_rows = list(read_tsv(legacy_dir / "nodes.tsv"))
    for row in node_rows:
        if row["node_type"] == "entity":
            new_id = store.entity(row["sequence_dna"], row["display_name"])
            if row["node_id"].startswith("URS"):
                store.accession(new_id, row["node_id"], "RNAcentral", "r28")
            store.accession(new_id, row["accession_number"], row["sequence_source"] or "legacy adapter", "pilot_v1")
        else:
            if row["node_type"] == "locus":
                new_id = f"LOC:{row['assembly'] or ASSEMBLY}:{row['chromosome']}:{row['start']}-{row['end']}:{row['strand'] or '.'}"
            else:
                new_id = row["node_id"]
            store.node(new_id, row["node_type"], row["display_name"])
            if row["node_type"] == "locus":
                store.conn.execute(
                    "INSERT OR IGNORE INTO locus_details(node_pk,assembly,chromosome,start,end,strand) VALUES(?,?,?,?,?,?)",
                    (store.node_pk[new_id], row["assembly"] or ASSEMBLY, row["chromosome"], int(row["start"]),
                     int(row["end"]), row["strand"] or "."),
                )
            elif row["node_type"] == "family":
                namespace = "Rfam" if new_id.startswith("RF") else "tRNA"
                store.conn.execute(
                    "INSERT OR IGNORE INTO family_details(node_pk,namespace,accession,family_name) VALUES(?,?,?,?)",
                    (store.node_pk[new_id], namespace, new_id, row["display_name"]),
                )
            elif row["node_type"] == "class":
                store.conn.execute(
                    "INSERT OR IGNORE INTO class_details(node_pk,class_name) VALUES(?,?)",
                    (store.node_pk[new_id], row["display_name"]),
                )
        old_to_new[row["node_id"]] = new_id

    for row in read_tsv(legacy_dir / "aliases.tsv"):
        if row["alias"] == "piR-33519":
            continue
        match_type, link_evidence, source = normalize_legacy_alias(
            row["alias"], row["match_type"], row["source"]
        )
        store.alias(row["alias"], old_to_new[row["node_id"]], match_type,
                    source, "pilot_v1", link_evidence)
    for row in read_tsv(legacy_dir / "relationships.tsv"):
        details = {key: row[key] for key in (
            "fragment_start", "fragment_end", "parent_length_with_cca", "cca_required", "db_parent_check"
        ) if row.get(key)}
        store.edge(old_to_new[row["start_node"]], row["relationship"], old_to_new[row["end_node"]],
                   row["evidence_type"], row["source"], "pilot_v1", row["source"], details)
    return old_to_new


def query_urs(code, row):
    values = urs_values(row.get("urs", ""))
    if code in EXTRA_QUERY_URS:
        return EXTRA_QUERY_URS[code]
    if code == "S5":
        return [value for value in values if value in S5_DIRECT]
    if code in {"N1", "N2"}:
        return values[:1]
    return values


def supplement(store: Store, selected_rows, raw_dir: Path, old_raw: Path, reference_raw: Path, cache_dir: Path):
    selected = {row["pilot_code"]: row for row in selected_rows}
    target = set()
    for row in selected_rows:
        target.update(urs_values(row.get("urs", "")))
        target.update(urs_values(row.get("synonyms_or_linked_ids", "")))
    for values in EXTRA_QUERY_URS.values():
        target.update(values)
    records = fetch_records(target, cache_dir)
    bed = parse_bed(old_raw / "rnacentral" / "homo_sapiens.GRCh38.r28.bed.gz", target)
    rfam = defaultdict(dict)
    for row in parse_mapping(old_raw / "rnacentral" / "id_mapping.rfam.r28.human.tsv"):
        if row["urs"] in target:
            rfam[row["urs"]][row["accession"]] = ("RNAcentral Rfam mapping", "r28")
    r28_rfam_ann = old_raw / "rnacentral" / "rfam_annotations.human.tsv"
    if r28_rfam_ann.exists():
        with r28_rfam_ann.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 2:
                    continue
                urs = normalize_urs(fields[0])
                fam = fields[1].strip()
                if urs in target and fam and fam not in rfam[urs]:
                    rfam[urs][fam] = ("RNAcentral Rfam annotations", "r28")
    r27_rfam = reference_raw / "rnacentral" / "id_mapping.rfam.human.tsv"
    if r27_rfam.exists():
        for row in parse_mapping(r27_rfam):
            if row["urs"] in target and row["accession"] not in rfam[row["urs"]]:
                rfam[row["urs"]][row["accession"]] = ("RNAcentral Rfam mapping", "r27 fallback")

    family_names = {}
    family_types = {}
    with gzip.open(old_raw / "rfam" / "family.txt.gz", "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                family_names[fields[0]] = fields[1]
            if len(fields) >= 19:
                family_types[fields[0]] = fields[18]

    def add_class_edge(node_id: str, raw_type: str, evidence_type: str, source: str, version: str, record: str):
        cls = class_name(raw_type or "")
        if not cls:
            return
        cls_id = f"CLASS:{cls}"
        store.node(cls_id, "class", cls)
        store.conn.execute("INSERT OR IGNORE INTO class_details(node_pk,class_name) VALUES(?,?)",
                           (store.node_pk[cls_id], cls))
        store.edge(node_id, "member_of", cls_id, evidence_type, source, version, record)

    urs_to_entity = {}
    for urs in sorted(target):
        data = records[urs]
        node_id = store.entity(data["sequence"], data.get("description", urs))
        urs_to_entity[urs] = node_id
        store.accession(node_id, urs, "RNAcentral API v1", "retrieved 2026-12-06")
        store.alias(urs.split("_")[0], node_id, "exact", "RNAcentral", "r28", "database_stated")
        store.alias(urs, node_id, "exact", "RNAcentral", "r28", "database_stated")
        add_class_edge(node_id, data.get("rna_type", ""), "database_RNA_type",
                       "RNAcentral API v1", "retrieved 2026-12-06", urs)
        for item in bed.get(urs, []):
            locus = f"LOC:{ASSEMBLY}:{item['chromosome']}:{item['start']}-{item['end']}:{item['strand']}"
            store.node(locus, "locus", locus)
            store.conn.execute(
                "INSERT OR IGNORE INTO locus_details(node_pk,assembly,chromosome,start,end,strand) VALUES(?,?,?,?,?,?)",
                (store.node_pk[locus], ASSEMBLY, item["chromosome"], item["start"], item["end"], item["strand"]),
            )
            store.edge(node_id, "located_at", locus, "database_record", "RNAcentral GRCh38 BED", "r28", urs)
            add_class_edge(node_id, item.get("rna_type", ""), "database_RNA_type",
                           "RNAcentral GRCh38 BED", "r28", urs)
        for family, family_source in sorted(rfam.get(urs, {}).items()):
            store.node(family, "family", family_names.get(family, family))
            store.conn.execute(
                "INSERT OR IGNORE INTO family_details(node_pk,namespace,accession,family_name) VALUES(?,?,?,?)",
                (store.node_pk[family], "Rfam", family, family_names.get(family, family)),
            )
            store.edge(node_id, "member_of", family, "database_cross_reference",
                       family_source[0], family_source[1], urs)
            add_class_edge(node_id, family_types.get(family, ""), "Rfam_family_type",
                           "Rfam family.txt", "15.1", f"{family}: {family_types.get(family, '')}")

    hgnc_locus_types = {}
    hgnc_by_sym = {}
    hgnc_by_id = {}
    hgnc_path = reference_raw / "hgnc" / "hgnc_complete_set.txt"
    if hgnc_path.exists():
        with hgnc_path.open("r", encoding="utf-8", errors="replace") as handle:
            for item in csv.DictReader(handle, delimiter="\t"):
                sym = (item.get("symbol") or "").strip()
                hid = (item.get("hgnc_id") or "").strip()
                if not sym:
                    continue
                if item.get("locus_type"):
                    hgnc_locus_types[sym] = item["locus_type"]
                prevs = [p.strip().strip('"') for p in (item.get("prev_symbol") or "").split("|") if p.strip().strip('"')]
                aliases_list = [a.strip().strip('"') for a in (item.get("alias_symbol") or "").split("|") if a.strip().strip('"')]
                rec = {
                    "symbol": sym,
                    "hgnc_id": hid,
                    "ensembl_gene_id": (item.get("ensembl_gene_id") or "").strip(),
                    "locus_type": item.get("locus_type", ""),
                    "fuzzy_names": prevs + aliases_list,
                }
                hgnc_by_sym[sym] = rec
                if hid:
                    hgnc_by_id[hid] = rec

    # Scan all 8 RNAcentral id_mapping.*.human.tsv files for in-scope URS records
    # so arbitrary gene names, RefSeq NR_..., Ensembl ENSG/ENST, and HGNC IDs resolve.
    id_mapping_files = [
        ("MIRBASE", old_raw / "rnacentral" / "id_mapping.mirbase.r28.human.tsv", "r28"),
        ("PIRBASE", old_raw / "rnacentral" / "id_mapping.pirbase.r28.human.tsv", "r28"),
        ("GTRNADB", old_raw / "rnacentral" / "id_mapping.gtrnadb.r28.human.tsv", "r28"),
        ("RFAM", old_raw / "rnacentral" / "id_mapping.rfam.r28.human.tsv", "r28"),
        ("HGNC", reference_raw / "rnacentral" / "id_mapping.hgnc.human.tsv", "r27"),
        ("REFSEQ", reference_raw / "rnacentral" / "id_mapping.refseq.human.tsv", "r27"),
        ("ENSEMBL_GENCODE", reference_raw / "rnacentral" / "id_mapping.ensembl_gencode.human.tsv", "r27"),
        ("SNODB", reference_raw / "rnacentral" / "id_mapping.snodb.human.tsv", "r27"),
    ]
    # Also include URS accessions already loaded from legacy miRNA/tRF adapter
    all_urs_nodes = dict(urs_to_entity)
    for acc_val, nid in store.conn.execute(
        "SELECT a.accession, n.node_id FROM node_accessions a JOIN nodes n USING(node_pk) "
        "WHERE a.namespace='RNAcentral' AND n.node_type='entity'"
    ).fetchall():
        all_urs_nodes.setdefault(normalize_urs(acc_val), nid)

    entity_gene_names = defaultdict(list)
    for db_tag, map_path, ver in id_mapping_files:
        if not map_path.exists():
            continue
        for mrow in parse_mapping(map_path):
            urs = mrow["urs"]
            if urs not in all_urs_nodes:
                continue
            nid = all_urs_nodes[urs]
            ext = mrow["accession"].strip()
            gname = mrow["name"].strip()
            src_label = f"RNAcentral {mrow['database']}"
            if ext and not ext.startswith("URS"):
                ltype = hgnc_by_id.get(ext, {}).get("locus_type", "") if mrow["database"] == "HGNC" else ""
                store.alias(ext, nid, "exact", src_label, ver, "database_stated", "yes", ltype)
            if gname:
                ltype = hgnc_locus_types.get(gname, "")
                store.alias(gname, nid, "exact", src_label, ver, "database_stated", "yes", ltype)
                if gname in hgnc_by_sym and gname not in entity_gene_names[nid]:
                    entity_gene_names[nid].append(gname)

    # Also attach HGNC fuzzy F1 (prev_symbol / alias_symbol) for every gene symbol on in-scope entities
    for nid, gnames in list(entity_gene_names.items()):
        for gname in gnames:
            hrec = hgnc_by_sym.get(gname)
            if not hrec:
                continue
            for fuzzy_sym in hrec["fuzzy_names"]:
                store.alias(fuzzy_sym, nid, "fuzzy F1", f"HGNC ({gname})", "hgnc",
                            "database_stated", "yes", hrec["locus_type"])

    for row in selected_rows:
        code = row["pilot_code"]
        for urs in query_urs(code, row):
            if urs not in urs_to_entity:
                continue
            node_id = urs_to_entity[urs]
            match = "fuzzy F6" if code in {"P3", "P4"} else "exact"
            locus_type = hgnc_locus_types.get(row["query_id"], "")
            store.alias(row["query_id"], node_id, match, "RNAcentral r28 / HGNC" if locus_type else "RNAcentral r28",
                        "r28", "database_stated", "yes", locus_type)

        if code == "T8":
            trna_node = store.conn.execute(
                "SELECT n.node_id FROM aliases a JOIN alias_links al USING(alias_id) JOIN nodes n USING(node_pk) "
                "WHERE a.alias_text=? AND n.node_type='entity' LIMIT 1",
                (row["query_id"],),
            ).fetchone()
            if trna_node:
                add_class_edge(trna_node[0], "tRNA", "RNA_class", "GtRNAdb hg38", "pilot_v1", row["query_id"])

    # Ensure all GtRNAdb tRNA gene names sharing a mature tRNA sequence (e.g. tRNA-Gly-GCC-1-2..1-5,
    # tRNA-Trp-CCA-3-2..3-3) are attached as exact aliases on that entity.
    gtrnadb_fa = old_raw / "gtrnadb" / "hg38-mature-tRNAs.fa"
    trna_seq_genes = defaultdict(list)
    if gtrnadb_fa.exists():
        cur_name = None
        cur_seq = []
        with gtrnadb_fa.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line = line.strip()
                if line.startswith(">"):
                    if cur_name and cur_seq:
                        trna_seq_genes[norm("".join(cur_seq))].append(cur_name)
                    m = re.match(r"^>Homo_sapiens_(tRNA-\S+)", line)
                    cur_name = m.group(1) if m else None
                    cur_seq = []
                elif line:
                    cur_seq.append(line)
            if cur_name and cur_seq:
                trna_seq_genes[norm("".join(cur_seq))].append(cur_name)
        for seq_dna, gnames in trna_seq_genes.items():
            eid = entity_id(seq_dna)
            if eid in store.node_pk:
                for g in gnames:
                    store.alias(g, eid, "exact", "GtRNAdb hg38 FASTA", "pilot_v1", "database_stated")
                add_class_edge(eid, "tRNA", "RNA_class", "GtRNAdb hg38", "pilot_v1", gnames[0])

    # T3' (5'-tRF-Gly-GCC): loose F5 matching across both 5'-tRF and 5'-half in MINTbase trf_source.tsv
    trf_source_path = old_raw / "mintbase" / "trf_source.tsv"
    if trf_source_path.exists():
        t3p_label = "5'-tRF-Gly-GCC"
        fam_gcc = "FAMILY:tRNA:Gly:GCC"
        if fam_gcc in store.node_pk:
            store.alias(t3p_label, fam_gcc, "fuzzy F5",
                        "MINTbase trf_source.tsv (5'-tRF matched loosely, includes 5'-half)",
                        "pilot_v1", "database_stated")
        for trow in read_tsv(trf_source_path):
            subtypes = trow.get("subtypes", "")
            if "5'-tRF" not in subtypes and "5'-half" not in subtypes:
                continue
            p_5trf = trow.get("parent_5_trf", "")
            p_5half = trow.get("parent_5_half", "")
            if "GlyGCC" not in p_5trf and "GlyGCC" not in p_5half:
                continue
            seq = trow.get("sequence_dna", "")
            if not seq:
                continue
            eid = store.entity(seq, trow.get("source_id", ""))
            store.accession(eid, trow.get("source_id", ""), "MINTbase export", "pilot_v1")
            store.alias(trow.get("source_id", ""), eid, "exact", "MINTbase trf_source.tsv", "pilot_v1", "database_stated")
            store.alias(t3p_label, eid, "fuzzy F5",
                        "MINTbase trf_source.tsv (5'-tRF matched loosely, includes 5'-half)",
                        "pilot_v1", "database_stated")
            add_class_edge(eid, "tRF", "database_RNA_type", "MINTbase export", "pilot_v1", trow.get("source_id", ""))
            if fam_gcc in store.node_pk:
                store.edge(eid, "member_of", fam_gcc, "database_RNA_type", "MINTbase trf_source.tsv", "pilot_v1", trow.get("source_id", ""))

    # Gene-symbol queries AND all HGNC symbols on in-scope entities resolve independently
    # to their own GENCODE gene loci (HGNC -> Ensembl ENSG -> GENCODE).
    pilot_gene_names = {row["query_id"] for row in selected_rows if not row["query_id"].startswith(("URS", "piR", "tRF", "hsa-"))}
    all_gene_names = set(pilot_gene_names)
    all_ensg_ids = set()
    for gnames in entity_gene_names.values():
        for g in gnames:
            all_gene_names.add(g)
            if g in hgnc_by_sym and hgnc_by_sym[g]["ensembl_gene_id"]:
                all_ensg_ids.add(hgnc_by_sym[g]["ensembl_gene_id"])

    gtf_path = reference_raw / "gencode" / "gencode.v49.basic.annotation.gtf.gz"
    genes_by_name, genes_by_ensg = parse_gtf_genes(gtf_path, all_gene_names, all_ensg_ids) if gtf_path.exists() else ({}, {})

    def attach_gene_locus(query_sym: str, target_entities):
        matched_genes = list(genes_by_name.get(query_sym, []))
        if not matched_genes and query_sym in hgnc_by_sym:
            ensg = hgnc_by_sym[query_sym]["ensembl_gene_id"].split(".")[0]
            if ensg:
                matched_genes = list(genes_by_ensg.get(ensg, []))
        for gene in matched_genes:
            locus = f"LOC:{ASSEMBLY}:{gene['chromosome']}:{gene['start']}-{gene['end']}:{gene['strand']}"
            store.node(locus, "locus", query_sym)
            store.conn.execute(
                "INSERT OR IGNORE INTO locus_details(node_pk,assembly,chromosome,start,end,strand) VALUES(?,?,?,?,?,?)",
                (store.node_pk[locus], ASSEMBLY, gene["chromosome"], gene["start"], gene["end"], gene["strand"]),
            )
            ltype = hgnc_locus_types.get(query_sym, "")
            store.alias(query_sym, locus, "exact", f"GENCODE / {gene['gene_id']}", "v49",
                        "database_stated", "yes", ltype)
            if query_sym in hgnc_by_sym:
                for fuzzy_sym in hgnc_by_sym[query_sym]["fuzzy_names"]:
                    store.alias(fuzzy_sym, locus, "fuzzy F1", f"HGNC ({query_sym}) -> GENCODE", "v49",
                                "database_stated", "yes", ltype)
            for node_id in target_entities:
                store.edge(node_id, "located_at", locus, "database_record", "GENCODE", "v49", gene["gene_id"])
                add_class_edge(node_id, gene.get("gene_type", ""), "database_RNA_type",
                               "GENCODE", "v49", f"{gene['gene_id']} ({gene.get('gene_type', '')})")

    for row in selected_rows:
        query = row["query_id"]
        if query in pilot_gene_names:
            direct_entities = [urs_to_entity[urs] for urs in query_urs(row["pilot_code"], row) if urs in urs_to_entity]
            attach_gene_locus(query, direct_entities)

    for nid, gnames in entity_gene_names.items():
        for gsym in gnames:
            if gsym not in pilot_gene_names:
                attach_gene_locus(gsym, [nid])

    # M7: mature miRNA derived from the SNORA2C host RNA.
    host = "URS0000552BBC_9606"
    if host in urs_to_entity:
        m7 = store.conn.execute(
            "SELECT n.node_id FROM aliases a JOIN alias_links al USING(alias_id) JOIN nodes n USING(node_pk) "
            "WHERE a.alias_text='hsa-miR-1291' AND n.node_type='entity' ORDER BY al.alias_link_id LIMIT 1"
        ).fetchone()
        if m7:
            store.edge(m7[0], "derived_from", urs_to_entity[host], "literature_supported",
                       "PMC3781368", "selected pilot evidence", "hsa-miR-1291/SNORA2C")

    # Normalize entity canonical_labels cleanly (official gene names first, multi-gene tRNA labels,
    # otherwise Rfam family · URS · length).
    pilot_qset = {row["query_id"] for row in selected_rows}
    for npk, nid, cur_label, length_nt in store.conn.execute(
        "SELECT n.node_pk, n.node_id, n.canonical_label, d.length_nt "
        "FROM nodes n JOIN entity_details d USING(node_pk) WHERE n.node_type='entity'"
    ).fetchall():
        alias_texts = [r[0] for r in store.conn.execute(
            "SELECT DISTINCT a.alias_text FROM alias_links al JOIN aliases a USING(alias_id) "
            "WHERE al.node_pk=? AND al.link_evidence!='unverified'", (npk,)
        ).fetchall()]
        trna_genes = sorted({a for a in alias_texts if a.startswith("tRNA-")})
        hgnc_genes = sorted({a for a in alias_texts if a in hgnc_by_sym})
        new_label = None
        if len(trna_genes) > 1:
            if len(trna_genes) <= 3:
                prefix = os.path.commonprefix(trna_genes)
                if prefix.endswith("-"):
                    suffixes = [g[len(prefix):] for g in trna_genes]
                    new_label = f"{prefix}{'/'.join(suffixes)}"
                else:
                    new_label = "/".join(trna_genes)
            else:
                new_label = f"{trna_genes[0]} (+{len(trna_genes) - 1} genes)"
        elif hgnc_genes and ("species" in (cur_label or "").lower() or (cur_label or "").startswith("Homo sapiens") or cur_label == nid):
            primary = next((g for g in hgnc_genes if g in pilot_qset), hgnc_genes[0])
            new_label = f"{primary} (+{len(hgnc_genes) - 1} genes)" if len(hgnc_genes) > 1 else primary
        elif "species" in (cur_label or "").lower() or (cur_label or "").startswith("Homo sapiens"):
            rfam_rows = store.conn.execute(
                "SELECT f.canonical_label FROM edges e JOIN nodes f ON f.node_pk=e.to_node_pk "
                "WHERE e.from_node_pk=? AND f.node_type='family' AND f.node_id LIKE 'RF%' LIMIT 1",
                (npk,),
            ).fetchall()
            urs_rows = store.conn.execute(
                "SELECT accession FROM node_accessions WHERE node_pk=? AND namespace='RNAcentral' LIMIT 1",
                (npk,),
            ).fetchall()
            urs_short = urs_rows[0][0].split("_")[0] if urs_rows else nid
            if rfam_rows:
                new_label = f"{rfam_rows[0][0]} · {urs_short} · {length_nt} nt"
            else:
                pir_aliases = [a for a in alias_texts if a.startswith("piR-")]
                new_label = f"{pir_aliases[0]} · {urs_short}" if pir_aliases else f"{urs_short} · {length_nt} nt"
        if new_label:
            store.conn.execute("UPDATE nodes SET canonical_label=? WHERE node_pk=?", (new_label, npk))

    # Same-level Locus <-> Locus relationships (same chromosome and strand):
    # contains (outer -> inner) vs overlaps (partial overlap, neither contains the other).
    loci = store.conn.execute(
        "SELECT n.node_id,l.chromosome,l.start,l.end,l.strand FROM nodes n JOIN locus_details l USING(node_pk)"
    ).fetchall()
    for i, left in enumerate(loci):
        for right in loci[i + 1:]:
            if left[0] == right[0] or left[1] != right[1] or left[4] != right[4]:
                continue
            l_start, l_end = left[2], left[3]
            r_start, r_end = right[2], right[3]
            if not (l_start < r_end and r_start < l_end):
                continue
            if l_start <= r_start and l_end >= r_end:
                store.edge(left[0], "contains", right[0], "calculated_from_coordinates",
                           "Pilot builder", RELEASE_ID, details={"assembly": ASSEMBLY})
            elif r_start <= l_start and r_end >= l_end:
                store.edge(right[0], "contains", left[0], "calculated_from_coordinates",
                           "Pilot builder", RELEASE_ID, details={"assembly": ASSEMBLY})
            else:
                start, end = sorted((left[0], right[0]))
                store.edge(start, "overlaps", end, "calculated_from_coordinates",
                           "Pilot builder", RELEASE_ID, details={"assembly": ASSEMBLY})

    # Same-level Entity <-> Entity subsequence_of (short -> long when no derived_from edge exists).
    derived_pairs = {
        (r[0], r[1]) for r in store.conn.execute(
            "SELECT from_node_pk, to_node_pk FROM edges WHERE edge_type='derived_from'"
        ).fetchall()
    }
    trf_pks = {
        r[0] for r in store.conn.execute(
            "SELECT e.from_node_pk FROM edges e JOIN nodes c ON c.node_pk=e.to_node_pk "
            "WHERE c.node_id='CLASS:tRF'"
        ).fetchall()
    }
    trna_pks = {
        r[0] for r in store.conn.execute(
            "SELECT e.from_node_pk FROM edges e JOIN nodes c ON c.node_pk=e.to_node_pk "
            "WHERE c.node_id='CLASS:tRNA'"
        ).fetchall()
    }
    entities = store.conn.execute(
        "SELECT n.node_pk, n.node_id, d.sequence_dna, d.length_nt "
        "FROM nodes n JOIN entity_details d USING(node_pk) ORDER BY d.length_nt"
    ).fetchall()
    for i, short_ent in enumerate(entities):
        s_pk, s_id, s_seq, s_len = short_ent
        if s_len < 15:
            continue
        for long_ent in entities[i + 1:]:
            l_pk, l_id, l_seq, l_len = long_ent
            if l_len <= s_len:
                continue
            if (s_pk, l_pk) in derived_pairs or (l_pk, s_pk) in derived_pairs:
                continue
            if s_pk in trf_pks and l_pk in trna_pks:
                continue
            pos = l_seq.find(s_seq)
            if pos != -1:
                store.edge(
                    s_id, "subsequence_of", l_id, "exact_sequence_match",
                    "Pilot builder", RELEASE_ID,
                    details={"fragment_start": str(pos + 1), "fragment_end": str(pos + s_len)},
                )
    return urs_to_entity


def build_resolutions(store: Store, selected_rows):
    conn = store.conn
    extra_rows = [
        {"pilot_code": "T1'", "query_id": "trna6_TrpCCA_12", "rna_class": "tRNA", "test_case": "Appendix B extra parent tRNA label"},
        {"pilot_code": "T3'", "query_id": "5'-tRF-Gly-GCC", "rna_class": "tRF", "test_case": "Appendix B extra F5 descriptive tRF"},
    ]
    all_rows = list(selected_rows) + [
        r for r in extra_rows if not any(x["pilot_code"] == r["pilot_code"] for x in selected_rows)
    ]
    for row in all_rows:
        code, query = row["pilot_code"], row["query_id"]
        conn.execute(
            "INSERT INTO pilot_queries(pilot_code,query_id,expected_rna_class,test_case,release_id) VALUES(?,?,?,?,?)",
            (code, query, row["rna_class"], row["test_case"], RELEASE_ID),
        )
        candidates, resolutions, _ = resolve_query(conn, query)
        for level in LEVELS:
            res = resolutions[level]
            conn.execute(
                "INSERT INTO query_resolutions(pilot_code,resolution_level,resolution_status,match_type,candidate_count) VALUES(?,?,?,?,?)",
                (code, level, res["resolution_status"], res["match_type"], res["candidate_count"]),
            )
            for pk, (_, direct, path) in candidates[level].items():
                conn.execute(
                    "INSERT INTO query_candidates(pilot_code,resolution_level,node_pk,direct_match,path) VALUES(?,?,?,?,?)",
                    (code, level, pk, int(direct), path),
                )


def export_tables(conn, out_dir: Path):
    exports = {
        "nodes.tsv": "SELECT node_id,node_type,canonical_label FROM nodes ORDER BY node_type,node_id",
        "accessions.tsv": "SELECT n.node_id,a.namespace,a.accession,a.source_name,a.source_version FROM node_accessions a JOIN nodes n USING(node_pk) ORDER BY n.node_id,a.namespace,a.accession",
        "aliases.tsv": (
            "SELECT a.alias_text AS alias,n.node_id,al.match_type,"
            "CASE WHEN al.source_version!='' THEN al.source_version||' / '||al.source_name ELSE al.source_name END AS source,"
            "al.link_evidence,al.in_scope,al.target_locus_type "
            "FROM aliases a JOIN alias_links al USING(alias_id) JOIN nodes n USING(node_pk) "
            "ORDER BY a.alias_text,n.node_id"
        ),
        "edges.tsv": "SELECT f.node_id AS from_node,e.edge_type,t.node_id AS to_node FROM edges e JOIN nodes f ON f.node_pk=e.from_node_pk JOIN nodes t ON t.node_pk=e.to_node_pk ORDER BY f.node_id,e.edge_type,t.node_id",
        "query_results.tsv": "SELECT p.pilot_code,p.query_id,r.resolution_level,r.resolution_status,r.match_type,r.candidate_count,GROUP_CONCAT(n.node_id,' | ') AS candidate_nodes FROM pilot_queries p JOIN query_resolutions r USING(pilot_code) LEFT JOIN query_candidates c ON c.pilot_code=r.pilot_code AND c.resolution_level=r.resolution_level LEFT JOIN nodes n USING(node_pk) GROUP BY p.pilot_code,p.query_id,r.resolution_level,r.resolution_status,r.match_type,r.candidate_count ORDER BY p.pilot_code,CASE r.resolution_level WHEN 'entity' THEN 1 WHEN 'locus' THEN 2 WHEN 'family' THEN 3 ELSE 4 END",
    }
    for filename, sql in exports.items():
        cursor = conn.execute(sql)
        fields = [item[0] for item in cursor.description]
        rows = [dict(zip(fields, row)) for row in cursor.fetchall()]
        write_tsv(out_dir / filename, fields, rows)


def write_validation_report(conn, checks, out_dir: Path):
    query_rows = conn.execute(
        "SELECT p.pilot_code,p.query_id,r.resolution_level,r.resolution_status,r.match_type,r.candidate_count "
        "FROM pilot_queries p JOIN query_resolutions r USING(pilot_code) "
        "ORDER BY p.pilot_code,CASE r.resolution_level WHEN 'entity' THEN 1 WHEN 'locus' THEN 2 WHEN 'family' THEN 3 ELSE 4 END"
    ).fetchall()
    check_html = "".join(
        f"<tr><td>{key}</td><td>{value}</td><td class='pass'>PASS</td></tr>" for key, value in sorted(checks.items())
    )
    query_html = "".join(
        "<tr>" + "".join(f"<td>{value}</td>" for value in row) + "</tr>" for row in query_rows
    )
    html = f"""<!doctype html><html><head><meta charset='utf-8'><title>RNA Pilot v2 validation</title>
<style>body{{font:14px/1.45 system-ui;margin:32px;color:#17222f}}h1{{margin-bottom:4px}}p{{color:#5e6b79}}table{{border-collapse:collapse;width:100%;margin:16px 0 30px}}th,td{{border:1px solid #dfe5ec;padding:7px 9px;text-align:left}}th{{background:#eef3f7}}.pass{{color:#1d7653;font-weight:700}}code{{background:#f1f4f7;padding:2px 4px}}</style></head><body>
<h1>RNA Identity Graph Pilot v2</h1><p>Release <code>{RELEASE_ID}</code>, assembly <code>{ASSEMBLY}</code>. All checks below passed.</p>
<h2>Build checks</h2><table><thead><tr><th>Check</th><th>Value</th><th>Status</th></tr></thead><tbody>{check_html}</tbody></table>
<h2>31-query resolution matrix</h2><table><thead><tr><th>Code</th><th>Query</th><th>Level</th><th>Status</th><th>Match</th><th>Candidates</th></tr></thead><tbody>{query_html}</tbody></table>
<h2>Provenance note</h2><p>The build uses local RNAcentral r28 mappings and GRCh38 coordinates. Stable URS sequence records were snapshotted from RNAcentral API v1 because the full local r28 FASTA was unavailable.</p>
</body></html>"""
    (out_dir / "validation_report.html").write_text(html, encoding="utf-8")


def validate(conn):
    checks = {}
    failures = []
    checks["pilot_query_count"] = conn.execute("SELECT COUNT(*) FROM pilot_queries").fetchone()[0]
    checks["entity_count"] = conn.execute("SELECT COUNT(*) FROM nodes WHERE node_type='entity'").fetchone()[0]
    checks["node_count"] = conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
    checks["edge_count"] = conn.execute("SELECT COUNT(*) FROM edges").fetchone()[0]
    checks["alias_link_count"] = conn.execute("SELECT COUNT(*) FROM alias_links").fetchone()[0]
    checks["missing_entity_details"] = conn.execute(
        "SELECT COUNT(*) FROM nodes n LEFT JOIN entity_details d USING(node_pk) WHERE n.node_type='entity' AND d.node_pk IS NULL"
    ).fetchone()[0]
    checks["non_md5_entity_ids"] = conn.execute(
        "SELECT COUNT(*) FROM nodes WHERE node_type='entity' AND node_id NOT GLOB 'ENT:[0-9a-f]*'"
    ).fetchone()[0]
    checks["fuzzy_in_resolution_status"] = conn.execute(
        "SELECT COUNT(*) FROM query_resolutions WHERE resolution_status LIKE 'fuzzy%'"
    ).fetchone()[0]
    checks["t6_bad_pir33519_alias"] = conn.execute(
        "SELECT COUNT(*) FROM aliases a JOIN alias_links al USING(alias_id) JOIN nodes n USING(node_pk) "
        "JOIN node_accessions x USING(node_pk) WHERE a.alias_text='piR-33519' AND x.accession='URS0000002D9E_9606'"
    ).fetchone()[0]
    checks["foreign_key_errors"] = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    checks["query_resolution_rows"] = conn.execute("SELECT COUNT(*) FROM query_resolutions").fetchone()[0]
    checks["source_file_records"] = conn.execute("SELECT COUNT(*) FROM source_files").fetchone()[0]
    checks["cca_required_edges"] = sum(
        1 for row in conn.execute("SELECT details_json FROM edge_evidence")
        if json.loads(row[0] or "{}").get("cca_required") == "yes"
    )
    expected_loci = {"M6": 2, "M8": 3, "T1": 5, "T2": 4, "T3": 10,
                     "T4": 10, "T5": 2, "T6": 1, "T7": 1}
    for code, expected in expected_loci.items():
        actual = conn.execute(
            "SELECT candidate_count FROM query_resolutions WHERE pilot_code=? AND resolution_level='locus'",
            (code,),
        ).fetchone()[0]
        checks[f"{code.lower()}_locus_candidates"] = actual
        if actual != expected:
            failures.append(f"{code} expected {expected} loci, found {actual}")
    if checks["pilot_query_count"] != 33: failures.append("expected 33 Pilot queries (31 + T1' + T3')")
    if checks["query_resolution_rows"] != 132: failures.append("expected 132 query resolution rows")
    if checks["cca_required_edges"] < 3: failures.append("expected at least three CCA-dependent relationship evidence rows")
    for key in ("missing_entity_details", "non_md5_entity_ids", "fuzzy_in_resolution_status",
                "t6_bad_pir33519_alias", "foreign_key_errors"):
        if checks[key] != 0: failures.append(f"{key}={checks[key]}")
    if failures:
        raise ValueError("Validation failed: " + "; ".join(failures))
    return checks


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--legacy-script", type=Path, required=True)
    parser.add_argument("--legacy-raw", type=Path, required=True)
    parser.add_argument("--selected-ids", type=Path, required=True)
    parser.add_argument("--reference-raw", type=Path, required=True)
    parser.add_argument("--schema", type=Path, default=Path(__file__).with_name("schema.sql"))
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    out = args.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    snapshot = out / "source_snapshot"
    snapshot.mkdir(exist_ok=True)
    shutil.copy2(args.selected_ids, snapshot / "selected_ids.original.tsv")
    selected_rows = prepare_selected(args.selected_ids, snapshot / "selected_ids.legacy_adapter.tsv")

    with tempfile.TemporaryDirectory(prefix="rna-pilot-v2-") as temp:
        legacy_out = Path(temp) / "legacy"
        subprocess.run([
            "python3", str(args.legacy_script), "--raw-dir", str(args.legacy_raw),
            "--selected-ids", str(snapshot / "selected_ids.legacy_adapter.tsv"),
            "--out-dir", str(legacy_out),
        ], check=True)

        db = out / "pilot_v2.sqlite"
        if db.exists():
            db.unlink()
        conn = sqlite3.connect(db)
        conn.execute("PRAGMA foreign_keys=ON")
        conn.executescript(args.schema.read_text(encoding="utf-8"))
        conn.execute(
            "INSERT INTO graph_releases VALUES(?,?,?,?)",
            (RELEASE_ID, datetime.now(timezone.utc).isoformat(), ASSEMBLY,
             "Versioned SQLite Pilot built from validated legacy adapters and 2026-12-06 selected IDs"),
        )
        store = Store(conn)
        load_legacy(store, legacy_out)
        supplement(store, selected_rows, args.legacy_raw, args.legacy_raw, args.reference_raw,
                   snapshot / "rnacentral_api")
        build_resolutions(store, selected_rows)

        source_paths = [args.selected_ids, args.legacy_script, args.legacy_raw / "download_manifest.tsv"]
        for path in source_paths:
            conn.execute(
                "INSERT INTO source_files(release_id,source_name,source_version,path,sha256,notes) VALUES(?,?,?,?,?,?)",
                (RELEASE_ID, path.name, "snapshot", str(path), sha256(path), "Used by v2 build"),
            )
        conn.commit()
        checks = validate(conn)
        export_tables(conn, out)
        write_validation_report(conn, checks, out)
        (out / "validation.json").write_text(json.dumps(checks, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        shutil.copy2(Path(__file__).with_name("README.md"), out / "README.md")
        conn.close()
    print(json.dumps({"database": str(out / 'pilot_v2.sqlite'), **checks}, indent=2))


if __name__ == "__main__":
    main()

