#!/usr/bin/env python3
"""Build the miRNA + tRF identity-graph pilot from the local source files."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path


NODE_FIELDS = [
    "node_id", "accession_number", "node_type", "record_type", "display_name",
    "sequence_dna", "taxon_id", "sequence_source", "assembly", "chromosome",
    "start", "end", "strand", "fragment_type_db", "exclusive_trna_space",
    "genomic_instances_db", "amino_acid", "anticodon", "locus_compartments",
    "compartment",
]
ALIAS_FIELDS = ["alias", "node_id", "match_type", "source"]
REL_FIELDS = [
    "start_node", "relationship", "end_node", "evidence_type", "source",
    "fragment_start", "fragment_end", "parent_length_with_cca", "cca_required",
    "db_parent_check",
]
QUERY_FIELDS = [
    "input", "query_level", "resolution_status", "candidate_nodes",
    "query_path", "evidence",
]
CHECK_FIELDS = [
    "pilot_code", "fragment_node", "fragment_id", "parent_node", "parent_names",
    "fragment_start", "fragment_end", "parent_length_with_cca", "cca_required",
    "gtrnadb_match", "mintmap_match", "db_parent_check",
]


def norm(seq):
    return re.sub(r"\s+", "", seq).upper().replace("U", "T")


def seq_id(seq):
    return "SEQ:" + hashlib.md5(norm(seq).encode("ascii")).hexdigest()


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fields, rows):
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def fasta(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    header, parts = None, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, norm("".join(parts))
                header, parts = line[1:].strip(), []
            else:
                parts.append(line.strip())
        if header is not None:
            yield header, norm("".join(parts))


def attrs(text):
    result = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
    return result


def status(nodes):
    return "unmappable" if not nodes else "unique" if len(set(nodes)) == 1 else "ambiguous"


def locus_id(chrom, start, end, strand):
    return f"LOC:{chrom}:{start}-{end}:{strand}"


def fragment_position(fragment, parent):
    fragment, parent = norm(fragment), norm(parent)
    base = parent.find(fragment)
    full = (parent + "CCA").find(fragment)
    if full < 0:
        return None
    return {
        "fragment_start": full + 1,
        "fragment_end": full + len(fragment),
        "parent_length_with_cca": len(parent) + 3,
        "cca_required": "yes" if base < 0 else "no",
    }


class Graph:
    def __init__(self):
        self.nodes = {}
        self.aliases = []
        self.rels = []
        self._aliases = set()
        self._rels = set()

    def node(self, **row):
        node_id = row["node_id"]
        if node_id not in self.nodes:
            self.nodes[node_id] = {field: row.get(field, "") for field in NODE_FIELDS}
            return
        current = self.nodes[node_id]
        for field, value in row.items():
            if field not in NODE_FIELDS or not value:
                continue
            if not current[field]:
                current[field] = value
            elif current[field] != value and field == "record_type":
                current[field] = "cross_class_sequence"
            elif current[field] != value and field in {"sequence_source", "locus_compartments"}:
                values = current[field].split("; ")
                if value not in values:
                    current[field] += "; " + value

    def alias(self, alias, node_id, match_type, source):
        key = (alias, node_id, match_type, source)
        if alias and key not in self._aliases:
            self._aliases.add(key)
            self.aliases.append(dict(alias=alias, node_id=node_id, match_type=match_type, source=source))

    def rel(self, start, relationship, end, evidence_type, source, **details):
        row = dict(start_node=start, relationship=relationship, end_node=end,
                   evidence_type=evidence_type, source=source)
        row.update(details)
        key = tuple(row.get(field, "") for field in REL_FIELDS)
        if key not in self._rels:
            self._rels.add(key)
            self.rels.append(row)

    def out(self, starts, relationships):
        starts, relationships = set(starts), set(relationships)
        return [r for r in self.rels if r["start_node"] in starts and r["relationship"] in relationships]

    def incoming(self, ends, relationships):
        ends, relationships = set(ends), set(relationships)
        return [r for r in self.rels if r["end_node"] in ends and r["relationship"] in relationships]


def mapping(path):
    rows = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6:
                rows.append(dict(urs=f[0] + "_9606", database=f[1], accession=f[2],
                                 taxon_id=f[3], rna_type=f[4], name=f[5]))
    return rows


def mirbase_fasta(path):
    by_acc, by_name = {}, {}
    for header, sequence in fasta(path):
        parts = header.split()
        if len(parts) >= 2 and parts[0].startswith("hsa-"):
            row = dict(name=parts[0], accession=parts[1], sequence=sequence)
            by_acc[row["accession"]] = row
            by_name[row["name"]] = row
    return by_acc, by_name


def mirbase_gff(path):
    result = defaultdict(list)
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip().split("\t")
            if len(f) != 9 or f[2] not in {"miRNA", "miRNA_primary_transcript"}:
                continue
            a = attrs(f[8])
            accession = a.get("Alias", a.get("ID", "")).split(",")[0]
            result[accession].append(dict(
                chrom=f[0], start=int(f[3]) - 1, end=int(f[4]), strand=f[6],
                name=a.get("Name", ""), gff_id=a.get("ID", ""),
                derives_from=a.get("Derives_from", ""), feature=f[2],
            ))
    return result


def dat_rfam(path):
    result, current = defaultdict(set), None
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("AC   "):
                current = line[5:].strip().rstrip(";")
            elif current and line.startswith("DR   RFAM;"):
                result[current].add(line.split(";")[1].strip())
            elif line.startswith("//"):
                current = None
    return result


def dead_note(path, accession):
    current, notes = None, []
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("AC   "):
                current, notes = line[5:].strip().rstrip(";"), []
            elif current == accession and line.startswith("CC   "):
                notes.append(line[5:].strip())
            elif current == accession and line.startswith("//"):
                return " ".join(notes)
    return ""


def rfam_families(path):
    result = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            f = line.rstrip().split("\t")
            if len(f) >= 19:
                result[f[0]] = dict(name=f[1], description=f[3], type=f[18])
    return result


def gtrnadb_records(path):
    result = []
    pattern = re.compile(r"^Homo_sapiens_(tRNA-[^ ]+) \(tRNAscan-SE ID: ([^)]+)\).*?chr([^:]+):(\d+)-(\d+) \(([+-])\)$")
    for header, sequence in fasta(path):
        match = pattern.match(header)
        if not match:
            continue
        name, scan_id, chrom, start, end, strand = match.groups()
        parts = name.split("-")
        result.append(dict(name=name, scan_id=scan_id, chrom="chr" + chrom,
                           start=int(start), end=int(end), strand=strand,
                           amino=parts[1], anticodon=parts[2], sequence=sequence))
    return result


def bed_records(path):
    result = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            f = line.rstrip().split("\t")
            if len(f) >= 6:
                result[f[3]] = dict(chrom=f[0], start=int(f[1]), end=int(f[2]), strand=f[5])
    return result


def mintmap_records(path):
    result = []
    for header, sequence in fasta(path):
        result.append(dict(name=header, sequence=sequence))
    return result


def family_chain(graph, parent, amino, anticodon, source):
    anti = f"FAMILY:tRNA:{amino}:{anticodon}"
    amino_node = f"FAMILY:tRNA:{amino}"
    graph.node(node_id=anti, node_type="family", record_type="anticodon_family",
               display_name=f"tRNA-{amino}-{anticodon}", amino_acid=amino, anticodon=anticodon)
    graph.node(node_id=amino_node, node_type="family", record_type="amino_acid_family",
               display_name=f"tRNA-{amino}", amino_acid=amino)
    graph.rel(parent, "member_of", anti, "parsed_tRNA_name", source)
    graph.rel(anti, "member_of", amino_node, "parsed_tRNA_name", source)
    graph.rel(amino_node, "member_of", "CLASS:tRNA", "RNA_class", source)


def add_gtrna_group(graph, records, beds, name_to_urs):
    sequence = records[0]["sequence"]
    urs = sorted({u for r in records for u in name_to_urs.get(r["name"], set())})
    parent = urs[0] if len(urs) == 1 else seq_id(sequence)
    graph.node(node_id=parent, accession_number=urs[0] if len(urs) == 1 else "",
               node_type="entity", record_type="mature_tRNA", display_name=records[0]["name"],
               sequence_dna=sequence, taxon_id="9606",
               sequence_source="GtRNAdb hg38 mature tRNA FASTA",
               amino_acid=records[0]["amino"], anticodon=records[0]["anticodon"],
               locus_compartments="nuclear")
    graph.alias(parent, parent, "exact", "RNAcentral r28 GtRNAdb mapping")
    for record in records:
        bed = beds[record["name"]]
        locus = locus_id(bed["chrom"], bed["start"], bed["end"], bed["strand"])
        graph.node(node_id=locus, accession_number=record["name"], node_type="locus",
                   record_type="tRNA_locus", display_name=record["name"], taxon_id="9606",
                   assembly="GRCh38", chromosome=bed["chrom"], start=bed["start"],
                   end=bed["end"], strand=bed["strand"], amino_acid=record["amino"],
                   anticodon=record["anticodon"], compartment="nuclear")
        graph.alias(record["name"], locus, "exact", "GtRNAdb hg38 BED")
        graph.alias(record["scan_id"], locus, "exact", "GtRNAdb hg38 FASTA")
        graph.rel(parent, "located_at", locus, "database_record", "GtRNAdb hg38 BED")
    family_chain(graph, parent, records[0]["amino"], records[0]["anticodon"], "GtRNAdb hg38")
    return parent


def qrow(input_value, level, nodes, paths, sources, forced=None):
    nodes = sorted(set(nodes))
    return dict(input=input_value, query_level=level,
                resolution_status=forced or status(nodes), candidate_nodes=" | ".join(nodes),
                query_path=" | ".join(sorted(set(paths))),
                evidence="; ".join(sorted(set(s for s in sources if s))))


def edge_parts(edges):
    return ([e["end_node"] for e in edges],
            [f"{e['start_node']} -> {e['relationship']} -> {e['end_node']}" for e in edges],
            [e["source"] for e in edges])


def query_mirnas(graph, selected):
    rows = []
    for code in [f"M{i}" for i in range(1, 9)]:
        query = selected[code]["query_id"]
        matches = [a for a in graph.aliases if a["alias"] == query]
        entities = sorted({a["node_id"] for a in matches})
        fuzzy = any(a["match_type"] != "exact" for a in matches)
        rows.append(qrow(query, "entity", entities,
                         [f"{query} -> {a['match_type']} alias -> {a['node_id']}" for a in matches],
                         [a["source"] for a in matches], "fuzzy" if fuzzy and len(entities) == 1 else None))
        prec = [e for e in graph.out(entities, {"derived_from"})
                if graph.nodes[e["end_node"]]["record_type"] == "precursor_miRNA"]
        precursor_nodes = sorted({e["end_node"] for e in prec})
        if not prec:
            precursor_nodes = [n for n in entities if graph.nodes[n]["record_type"] == "precursor_miRNA"]
            rows.append(qrow(query, "precursor", precursor_nodes,
                             [f"{n} is the precursor entity" for n in precursor_nodes],
                             ["miRBase v22"] if precursor_nodes else []))
        else:
            rows.append(qrow(query, "precursor", *edge_parts(prec)))
        loci = graph.out(precursor_nodes, {"located_at"})
        rows.append(qrow(query, "source_locus", *edge_parts(loci)))
        fam = [e for e in graph.out(precursor_nodes, {"member_of"})
               if graph.nodes[e["end_node"]]["record_type"] == "miRNA_precursor_family"]
        rows.append(qrow(query, "family", *edge_parts(fam)))
        classes = [e for e in graph.out(entities, {"member_of", "associated_with_class"})
                   if e["end_node"].startswith("CLASS:")]
        rows.append(qrow(query, "class", *edge_parts(classes)))
    return rows


def query_trfs(graph, inputs):
    rows = []
    for query in inputs:
        matches = [a for a in graph.aliases if a["alias"] == query]
        starts = sorted({a["node_id"] for a in matches})
        entities = [n for n in starts if graph.nodes[n]["node_type"] == "entity"]
        loci = [n for n in starts if graph.nodes[n]["node_type"] == "locus"]
        inverse = graph.incoming(loci, {"located_at"})
        entities = sorted(set(entities + [e["start_node"] for e in inverse]))
        fuzzy = any(a["match_type"] != "exact" for a in matches)
        paths = [f"{query} -> {a['match_type']} alias -> {a['node_id']}" for a in matches]
        paths += [f"{e['end_node']} <- located_at <- {e['start_node']}" for e in inverse]
        rows.append(qrow(query, "entity", entities, paths, [a["source"] for a in matches],
                         "fuzzy" if fuzzy and len(entities) == 1 else None))
        fragments = [n for n in entities if graph.nodes[n]["fragment_type_db"]]
        parent_edges = [e for e in graph.out(fragments, {"derived_from"})
                        if graph.nodes[e["end_node"]]["record_type"] == "mature_tRNA"]
        parents = sorted({e["end_node"] for e in parent_edges})
        if parent_edges:
            rows.append(qrow(query, "parent_tRNA", *edge_parts(parent_edges)))
        else:
            parents = [n for n in entities if graph.nodes[n]["record_type"] == "mature_tRNA"]
            rows.append(qrow(query, "parent_tRNA", parents,
                             [f"{n} is the mature tRNA entity" for n in parents],
                             [graph.nodes[n]["sequence_source"] for n in parents]))
        source_loci = graph.out(parents, {"located_at"})
        rows.append(qrow(query, "source_locus", *edge_parts(source_loci)))
        anti = [e for e in graph.out(parents, {"member_of"})
                if graph.nodes[e["end_node"]]["record_type"] == "anticodon_family"]
        rows.append(qrow(query, "anticodon_family", *edge_parts(anti)))
        amino = graph.out([e["end_node"] for e in anti], {"member_of"})
        rows.append(qrow(query, "amino_acid_family", *edge_parts(amino)))
        class_starts = fragments or [e["end_node"] for e in amino]
        classes = [e for e in graph.out(class_starts, {"member_of", "associated_with_class"})
                   if e["end_node"].startswith("CLASS:")]
        rows.append(qrow(query, "class", *edge_parts(classes)))
    return rows


def build(raw_dir, selected_ids, out_dir):
    raw_dir, out_dir = Path(raw_dir), Path(out_dir)
    selected = {r["pilot_code"]: r for r in read_tsv(selected_ids)}
    graph = Graph()
    for name in ["miRNA", "tRF", "tRNA", "piRNA"]:
        graph.node(node_id="CLASS:" + name, node_type="class", record_type="rna_class", display_name=name)

    # miRNA nodes, loci, relationships, and families.
    mb = raw_dir / "mirbase" / "v22"
    mature_acc, mature_name = mirbase_fasta(mb / "mature.fa")
    precursor_acc, precursor_name = mirbase_fasta(mb / "hairpin.fa")
    gff = mirbase_gff(mb / "hsa.gff3")
    mb_map = mapping(raw_dir / "rnacentral" / "id_mapping.mirbase.r28.human.tsv")
    mb_to_urs = {r["accession"]: r["urs"] for r in mb_map}
    primary, precursors = {}, set()
    for code in [f"M{i}" for i in range(1, 8)]:
        query = selected[code]["query_id"]
        record = mature_name.get(query) or precursor_name.get(query)
        if not record:
            raise ValueError(f"Missing miRBase query: {query}")
        primary[code] = record["accession"]
        if record["accession"].startswith("MIMAT"):
            precursors.update(x["derives_from"] for x in gff[record["accession"]] if x["derives_from"])
        else:
            precursors.add(record["accession"])
    accessions = set(primary.values()) | precursors
    entity = {}
    for acc in sorted(accessions):
        record = mature_acc.get(acc) or precursor_acc.get(acc)
        if not record or acc not in mb_to_urs:
            raise ValueError(f"Missing sequence or RNAcentral r28 mapping: {acc}")
        node = mb_to_urs[acc]
        entity[acc] = node
        kind = "mature_miRNA" if acc.startswith("MIMAT") else "precursor_miRNA"
        graph.node(node_id=node, accession_number=acc, node_type="entity", record_type=kind,
                   display_name=record["name"], sequence_dna=record["sequence"], taxon_id="9606",
                   sequence_source="miRBase v22 FASTA")
        graph.alias(record["name"], node, "exact", "miRBase v22 FASTA")
        graph.alias(acc, node, "exact", "miRBase v22 FASTA")
        graph.alias(node, node, "exact", "RNAcentral r28 miRBase mapping")
        graph.rel(node, "member_of", "CLASS:miRNA", "database_RNA_type", "miRBase v22")
    gff_locus = {}
    for acc in sorted(accessions):
        for record in gff[acc]:
            locus = locus_id(record["chrom"], record["start"], record["end"], record["strand"])
            gff_locus[record["gff_id"]] = locus
            graph.node(node_id=locus, accession_number=record["gff_id"], node_type="locus",
                       record_type="miRNA_locus", display_name=record["name"], taxon_id="9606",
                       assembly="GRCh38", chromosome=record["chrom"], start=record["start"],
                       end=record["end"], strand=record["strand"], compartment="nuclear")
            graph.rel(entity[acc], "located_at", locus, "database_record",
                      f"miRBase v22 hsa.gff3 {record['gff_id']}")
    for acc in sorted(a for a in accessions if a.startswith("MIMAT")):
        for record in gff[acc]:
            parent = record["derives_from"]
            if parent not in entity:
                continue
            graph.rel(entity[acc], "derived_from", entity[parent], "database_record",
                      f"miRBase v22 hsa.gff3 Derives_from={parent}")
            parent_record = gff[parent][0]
            if (record["chrom"] == parent_record["chrom"] and record["strand"] == parent_record["strand"]
                    and parent_record["start"] <= record["start"] <= record["end"] <= parent_record["end"]):
                graph.rel(gff_locus[record["gff_id"]], "contained_in",
                          gff_locus[parent_record["gff_id"]], "calculated_from_coordinates",
                          "miRBase v22 hsa.gff3")
    rfam_map = defaultdict(list)
    for row in mapping(raw_dir / "rnacentral" / "id_mapping.rfam.r28.human.tsv"):
        rfam_map[row["urs"]].append(row)
    dat = dat_rfam(mb / "miRNA.dat")
    families = rfam_families(raw_dir / "rfam" / "family.txt.gz")
    for acc in sorted(precursors):
        sources = defaultdict(set)
        for family in dat.get(acc, set()):
            sources[family].add(f"miRBase v22 miRNA.dat {acc} DR RFAM")
        for row in rfam_map[entity[acc]]:
            if row["rna_type"] == "pre_miRNA":
                sources[row["accession"]].add(f"RNAcentral r28 Rfam mapping {entity[acc]}")
        for family_id, source_set in sorted(sources.items()):
            family = families.get(family_id)
            if not family or "miRNA" not in family["type"]:
                continue
            graph.node(node_id=family_id, accession_number=family_id, node_type="family",
                       record_type="miRNA_precursor_family", display_name=family["name"])
            for source in sorted(source_set):
                graph.rel(entity[acc], "member_of", family_id, "database_cross_reference", source)
            graph.rel(family_id, "member_of", "CLASS:miRNA", "Rfam_family_type",
                      f"Rfam family.txt {family_id}: {family['type']}")

    # tRF entities, including the two cross-class miRNA cases.
    trf_rows = list(read_tsv(raw_dir / "mintbase" / "trf_source.tsv"))
    trf_by_seq = {norm(r["sequence_dna"]): r for r in trf_rows}
    fragment_nodes, fragment_rows = {}, {}
    for code in ["M6", "M8"] + [f"T{i}" for i in range(1, 8)]:
        sequence = norm(selected[code]["known_sequence_dna"])
        trf = trf_by_seq.get(sequence)
        if not trf:
            raise ValueError(f"Missing MINTbase sequence: {code}")
        if code in {"M6", "T6"}:
            node = selected[code]["urs"]
        elif code == "M8":
            node = "SEQ:c6910069653dd668f93cef53fe895d69"
        else:
            node = seq_id(sequence)
        fragment_nodes[code], fragment_rows[code] = node, trf
        parent_text = " ".join(trf[f] for f in ["parent_5_half", "parent_5_tRF", "parent_i_tRF", "parent_3_tRF", "parent_3_half"])
        compartments = []
        if "(n)" in parent_text: compartments.append("nuclear")
        if "(mt)" in parent_text: compartments.append("mitochondrial")
        if "(mt-la)" in parent_text: compartments.append("nuclear mitochondrial-like")
        graph.node(node_id=node, accession_number=trf["source_id"], node_type="entity",
                   record_type="tRF_fragment", display_name=trf["source_id"], sequence_dna=sequence,
                   taxon_id="9606", sequence_source="MINTbase export trf_source.tsv",
                   fragment_type_db=trf["subtypes"], exclusive_trna_space=trf["exclusive_trna_space"],
                   genomic_instances_db=trf["genomic_instances"],
                   locus_compartments="; ".join(compartments))
        graph.alias(trf["source_id"], node, "exact", "MINTbase export trf_source.tsv")
        if selected[code]["query_id"] != trf["source_id"]:
            match_type = "historical_name_sequence_only" if code == "M8" else "sequence_bridge"
            graph.alias(selected[code]["query_id"], node, match_type, "selected_ids.tsv sequence evidence")
        graph.rel(node, "member_of", "CLASS:tRF", "database_RNA_type", "MINTbase export")
    graph.alias("MIMAT0005927", fragment_nodes["M8"], "historical_name_sequence_only", "selected_ids.tsv")
    graph.alias("MI0006410", fragment_nodes["M8"], "historical_name_sequence_only", "miRBase v22 miRNA.dead")
    graph.rel(fragment_nodes["M8"], "associated_with_class", "CLASS:miRNA", "historical_record",
              "miRBase v22 miRNA.dead MI0006410: " + dead_note(mb / "miRNA.dead", "MI0006410"))
    graph.alias("tDR-59:76-Ala-AGC-1", fragment_nodes["T7"], "sequence_bridge", "selected_ids.tsv")

    # T6 is cross-class: MINTbase identifies the sequence as a tRF, while the
    # RNAcentral r28 piRBase mapping identifies the same URS as a piRNA.
    pirbase_rows = [
        row for row in mapping(raw_dir / "rnacentral" / "id_mapping.pirbase.r28.human.tsv")
        if row["urs"] == fragment_nodes["T6"]
    ]
    if len(pirbase_rows) != 1:
        raise ValueError(f"T6: expected one RNAcentral r28 piRBase mapping, found {len(pirbase_rows)}")
    t6_pirbase = pirbase_rows[0]
    if t6_pirbase["accession"] != "piR-hsa-28877" or t6_pirbase["rna_type"] != "piRNA":
        raise ValueError(f"T6: unexpected RNAcentral r28 piRBase mapping: {t6_pirbase}")
    historical_pirna_aliases = {
        value.strip() for value in selected["T6"]["synonyms_or_linked_ids"].split(";") if value.strip()
    }
    for alias in sorted(historical_pirna_aliases - {t6_pirbase["accession"]}):
        graph.alias(alias, fragment_nodes["T6"], "exact", "selected_ids.tsv")
    pirbase_source = (
        "RNAcentral r28 piRBase mapping "
        f"{t6_pirbase['urs']} -> {t6_pirbase['accession']} -> {t6_pirbase['rna_type']}"
    )
    graph.alias(t6_pirbase["accession"], fragment_nodes["T6"], "exact", pirbase_source)
    graph.rel(fragment_nodes["T6"], "member_of", "CLASS:piRNA", "database_RNA_type",
              pirbase_source)

    # Descriptive Gly-GCC query: 96 strict 5_tRF and 120 broad 5_tRF/5_half candidates.
    strict, broad = [], []
    for trf in trf_rows:
        is_strict = "GlyGCC" in trf["parent_5_tRF"]
        is_half = "GlyGCC" in trf["parent_5_half"]
        if not is_strict and not is_half:
            continue
        sequence, node = norm(trf["sequence_dna"]), seq_id(trf["sequence_dna"])
        for code, known in fragment_rows.items():
            if norm(known["sequence_dna"]) == sequence:
                node = fragment_nodes[code]
                break
        graph.node(node_id=node, accession_number=trf["source_id"], node_type="entity",
                   record_type="tRF_fragment", display_name=trf["source_id"], sequence_dna=sequence,
                   taxon_id="9606", sequence_source="MINTbase export trf_source.tsv",
                   fragment_type_db=trf["subtypes"], exclusive_trna_space=trf["exclusive_trna_space"],
                   genomic_instances_db=trf["genomic_instances"])
        graph.alias(trf["source_id"], node, "exact", "MINTbase export trf_source.tsv")
        graph.alias("5'-tRF-Gly-GCC", node, "family_fuzzy", "MINTbase GlyGCC parent annotation")
        graph.rel(node, "member_of", "CLASS:tRF", "database_RNA_type", "MINTbase export")
        if is_strict: strict.append(node)
        if is_strict or is_half: broad.append(node)

    # Parent tRNAs and GRCh38 loci from exact sequence matching with an appended CCA.
    gtrna = gtrnadb_records(raw_dir / "gtrnadb" / "hg38-mature-tRNAs.fa")
    beds = bed_records(raw_dir / "gtrnadb" / "hg38-tRNAs.bed")
    name_to_urs = defaultdict(set)
    for row in mapping(raw_dir / "rnacentral" / "id_mapping.gtrnadb.r28.human.tsv"):
        name_to_urs[row["name"]].add(row["urs"])
    mintmap = mintmap_records(raw_dir / "mintbase" / "mintmap_v1" / "tRNAspace.Spliced.Sequences.MINTmap_v1.fa")
    mintmap_sequences = {r["sequence"] for r in mintmap}
    checks = []
    for code in ["M6", "M8", "T1", "T2", "T3", "T4", "T6", "T7"]:
        fragment = norm(selected[code]["known_sequence_dna"])
        groups = defaultdict(list)
        for record in gtrna:
            if fragment_position(fragment, record["sequence"]):
                groups[record["sequence"]].append(record)
        for sequence, records in sorted(groups.items()):
            parent = add_gtrna_group(graph, records, beds, name_to_urs)
            position = fragment_position(fragment, sequence)
            mint_match = "yes" if sequence in mintmap_sequences else "no"
            check = "agree" if mint_match == "yes" else "GtRNAdb_only"
            graph.rel(fragment_nodes[code], "derived_from", parent, "exact_sequence_match",
                      "GtRNAdb hg38 mature tRNA + CCA", db_parent_check=check, **position)
            checks.append(dict(pilot_code=code, fragment_node=fragment_nodes[code],
                               fragment_id=fragment_rows[code]["source_id"], parent_node=parent,
                               parent_names=" | ".join(sorted(r["name"] for r in records)),
                               gtrnadb_match="yes", mintmap_match=mint_match,
                               db_parent_check=check, **position))

    # T5 is absent from GtRNAdb; MINTmap has one sequence at two loci.
    t5_fragment = norm(selected["T5"]["known_sequence_dna"])
    t5_hits = [r for r in mintmap if fragment_position(t5_fragment, r["sequence"])]
    if len(t5_hits) != 2 or len({r["sequence"] for r in t5_hits}) != 1:
        raise ValueError("T5 must match one MINTmap parent sequence at two loci")
    t5_sequence, t5_parent = t5_hits[0]["sequence"], "URS000025B782_9606"
    graph.node(node_id=t5_parent, accession_number=t5_parent, node_type="entity",
               record_type="mature_tRNA", display_name="MT-TS1 / tRNA-Ser-TGA",
               sequence_dna=t5_sequence, taxon_id="9606",
               sequence_source="MINTmap v1 tRNAspace FASTA", amino_acid="Ser", anticodon="TGA",
               locus_compartments="mitochondrial; nuclear mitochondrial-like")
    graph.alias(t5_parent, t5_parent, "exact", "selected_ids.tsv RNAcentral parent ID")
    mt = json.loads((raw_dir / "ensembl" / "MT-TS1.GRCh38.json").read_text())
    lifted = json.loads((raw_dir / "ensembl" / "trnalookalike6.GRCh37_to_GRCh38.json").read_text())["mappings"][0]["mapped"]
    t5_loci = [
        dict(name="MT-TS1", chrom="chrM", start=mt["start"] - 1, end=mt["end"],
             strand="+" if mt["strand"] == 1 else "-", compartment="mitochondrial",
             source="Ensembl REST GRCh38 MT-TS1"),
        dict(name="trnalookalike6_SerTGA_1", chrom="chr" + lifted["seq_region_name"],
             start=lifted["start"] - 1, end=lifted["end"],
             strand="+" if lifted["strand"] == 1 else "-", compartment="nuclear mitochondrial-like",
             source="MINTmap GRCh37 locus mapped to GRCh38 by Ensembl REST"),
    ]
    for item in t5_loci:
        locus = locus_id(item["chrom"], item["start"], item["end"], item["strand"])
        graph.node(node_id=locus, accession_number=item["name"], node_type="locus",
                   record_type="tRNA_locus", display_name=item["name"], taxon_id="9606",
                   assembly="GRCh38", chromosome=item["chrom"], start=item["start"], end=item["end"],
                   strand=item["strand"], amino_acid="Ser", anticodon="TGA",
                   compartment=item["compartment"])
        graph.alias(item["name"], locus, "exact", item["source"])
        graph.rel(t5_parent, "located_at", locus, "database_record", item["source"])
    family_chain(graph, t5_parent, "Ser", "TGA", "MINTmap v1")
    position = fragment_position(t5_fragment, t5_sequence)
    graph.rel(fragment_nodes["T5"], "derived_from", t5_parent, "exact_sequence_match",
              "MINTmap v1 mature tRNA + CCA", db_parent_check="MINTmap_only_expected", **position)
    checks.append(dict(pilot_code="T5", fragment_node=fragment_nodes["T5"],
                       fragment_id=fragment_rows["T5"]["source_id"], parent_node=t5_parent,
                       parent_names=" | ".join(sorted(r["name"] for r in t5_hits)),
                       gtrnadb_match="no", mintmap_match="yes",
                       db_parent_check="MINTmap_only_expected", **position))

    # T8 is one tRNA sequence at five loci and is not a parent of T3/T4.
    t8_seed = next(r for r in gtrna if r["name"] == "tRNA-Gly-GCC-1-1")
    t8_parent = add_gtrna_group(graph, [r for r in gtrna if r["sequence"] == t8_seed["sequence"]],
                                beds, name_to_urs)
    if t8_parent != selected["T8"]["urs"]:
        raise ValueError("T8 RNAcentral r28 mapping mismatch")
    t1_locus = next(locus_id(beds[r["name"]]["chrom"], beds[r["name"]]["start"],
                             beds[r["name"]]["end"], beds[r["name"]]["strand"])
                    for r in gtrna if r["scan_id"] == "chr12.trna6")
    graph.alias("trna6_TrpCCA_12", t1_locus, "exact", "MINTmap v1 locus label")

    queries = query_mirnas(graph, selected)
    inputs = [selected[f"T{i}"]["query_id"] for i in range(1, 9)]
    inputs += ["trna6_TrpCCA_12", "tRF-17-0RER9LJ", "tRF-18-SR991HD2"]
    queries += query_trfs(graph, inputs)
    queries.append(qrow("5'-tRF-Gly-GCC", "entity_strict", strict,
                        [f"5'-tRF-Gly-GCC -> family_fuzzy alias -> {n}" for n in strict],
                        ["MINTbase parent_5_tRF contains GlyGCC"], "ambiguous"))
    queries.append(qrow("5'-tRF-Gly-GCC", "entity_broad", broad,
                        [f"5'-tRF-Gly-GCC -> family_fuzzy alias -> {n}" for n in broad],
                        ["MINTbase parent_5_tRF or parent_5_half contains GlyGCC"], "ambiguous"))

    nodes = sorted(graph.nodes.values(), key=lambda r: (r["node_type"], r["node_id"]))
    aliases = sorted(graph.aliases, key=lambda r: (r["alias"], r["node_id"], r["source"]))
    rels = sorted(graph.rels, key=lambda r: (r["start_node"], r["relationship"], r["end_node"], r["source"]))
    queries.sort(key=lambda r: (r["input"], r["query_level"]))
    checks.sort(key=lambda r: (r["pilot_code"], r["parent_node"]))
    validate(nodes, aliases, rels, queries, checks, fragment_nodes, strict, broad, t6_pirbase)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(out_dir / "nodes.tsv", NODE_FIELDS, nodes)
    write_tsv(out_dir / "aliases.tsv", ALIAS_FIELDS, aliases)
    write_tsv(out_dir / "relationships.tsv", REL_FIELDS, rels)
    write_tsv(out_dir / "query_results.tsv", QUERY_FIELDS, queries)
    write_tsv(out_dir / "trf_parent_check.tsv", CHECK_FIELDS, checks)
    print(f"Wrote {len(nodes)} nodes, {len(aliases)} aliases, {len(rels)} relationships, "
          f"{len(queries)} query rows, and {len(checks)} parent checks to {out_dir}")


def validate(nodes, aliases, rels, queries, checks, fragments, strict, broad, t6_pirbase):
    by_id = {r["node_id"]: r for r in nodes}
    if len(by_id) != len(nodes):
        raise ValueError("Duplicate node IDs")
    if any(r["node_type"] == "entity" and not r["sequence_dna"] for r in nodes):
        raise ValueError("Every entity node must store its full sequence")
    for row in nodes:
        if row["node_type"] == "locus" and (row["assembly"] != "GRCh38" or not row["chromosome"]
                or int(row["start"]) >= int(row["end"])):
            raise ValueError(f"Invalid GRCh38 BED locus: {row['node_id']}")
    if any(r["start_node"] not in by_id or r["end_node"] not in by_id for r in rels):
        raise ValueError("Relationship points to a missing node")
    if any(a["node_id"] not in by_id for a in aliases):
        raise ValueError("Alias points to a missing node")
    if any("Desired Outcomes" in r["source"] for r in rels):
        raise ValueError("Project prose cannot be biological evidence")
    for row in queries:
        if any(n not in by_id for n in row["candidate_nodes"].split(" | ") if n):
            raise ValueError("Query points to a missing node")
    triples = {(r["start_node"], r["relationship"], r["end_node"]) for r in rels}
    if ("URS00000AF93C_9606", "member_of", "RF00658") not in triples:
        raise ValueError("miR-21 family must resolve to RF00658")
    m4 = [r for r in queries if r["input"] == "hsa-let-7a-5p" and r["query_level"] == "family"]
    if len(m4) != 1 or m4[0]["candidate_nodes"] != "RF00027":
        raise ValueError("M4 family must resolve uniquely to RF00027")
    if fragments["T3"] == fragments["T4"]:
        raise ValueError("T3 and T4 must be separate nodes")
    expected_pirbase_source = (
        "RNAcentral r28 piRBase mapping "
        f"{t6_pirbase['urs']} -> {t6_pirbase['accession']} -> {t6_pirbase['rna_type']}"
    )
    if not any(a["alias"] == "piR-hsa-28877" and a["node_id"] == fragments["T6"]
               and a["source"] == expected_pirbase_source for a in aliases):
        raise ValueError("T6 piR-hsa-28877 alias must come from the parsed RNAcentral r28 piRBase mapping")
    if not any(r["start_node"] == fragments["T6"] and r["relationship"] == "member_of"
               and r["end_node"] == "CLASS:piRNA" and r["source"] == expected_pirbase_source
               for r in rels):
        raise ValueError("T6 piRNA class must come from the parsed RNAcentral r28 piRBase mapping")
    if any(r["start_node"] in {fragments["T3"], fragments["T4"]}
           and r["relationship"] == "derived_from" and r["end_node"] == "URS000063FB43_9606"
           for r in rels):
        raise ValueError("T8 is not a T3/T4 parent")
    expected = {"M6": 1, "M8": 3, "T1": 5, "T2": 4, "T3": 10,
                "T4": 10, "T5": 2, "T6": 1, "T7": 1}
    for code, count in expected.items():
        parents = {r["end_node"] for r in rels
                   if r["start_node"] == fragments[code] and r["relationship"] == "derived_from"
                   and by_id[r["end_node"]]["record_type"] == "mature_tRNA"}
        loci = {r["end_node"] for r in rels
                if r["start_node"] in parents and r["relationship"] == "located_at"}
        if len(loci) != count:
            raise ValueError(f"{code}: expected {count} parent loci, found {len(loci)}")
    cca = {r["pilot_code"] for r in checks if r["cca_required"] == "yes"}
    if not {"M6", "M8", "T7"}.issubset(cca):
        raise ValueError("CCA-dependent matches are incomplete")
    if len(set(strict)) != 96 or len(set(broad)) != 120:
        raise ValueError(f"Expected 96 strict and 120 broad Gly-GCC candidates; got {len(set(strict))}/{len(set(broad))}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--selected-ids", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args()
    build(args.raw_dir, args.selected_ids, args.out_dir)


if __name__ == "__main__":
    main()
