# SPDX-License-Identifier: GPL-3.0-or-later
"""Build the lists of one bundle from its annotation and member snapshot.

scripts/build.py describes the columns, ID sources, and formats.
"""

import re
from pathlib import Path
from urllib.parse import unquote

from .common import (
    ROOT,
    local_path,
    read_lines,
    read_tsv,
    truth_path,
    write_tsv,
)

HEADER = ("gene_id", "Name", "biotype")
GENE_TYPES = {"gene", "ncRNA_gene", "pseudogene"}
SKIPPED_ROLES = {"alt-scaffold", "fix-patch", "novel-patch"}
GENE_ID = re.compile(r"GeneID:[0-9]+")
NCBI_GENE = re.compile(r"Source:NCBI gene[^%]*%3BAcc:([0-9]+)")
GTF_ID = re.compile(r'gene_id "([^"]*)"')
GTF_NAME = re.compile(r'gene_name "([^"]*)"')
GTF_BIOTYPE = re.compile(r'gene_biotype "([^"]*)"')
# The transcript of a GHOST GFF2 mRNA line up to its ".v" version.
TARGET_GENE = re.compile(r"Target [^ :]+:([^ ;]+?)\.v[0-9]")


def target_gene(kind: str, attributes: str) -> str:
    """Return the gene of a GHOST GFF2 mRNA line, or "" for any other line."""
    if kind == "mRNA" and (match := TARGET_GENE.match(attributes)):
        return match.group(1)
    return ""


def gff3_gene(attributes: str, id_fallback: bool) -> tuple[str, str, str]:
    """Return gene_id, Name, and biotype from GFF3 attributes.

    GFF3 escapes characters such as ; and , as %3B and %2C. The values are
    decoded.
    """
    gene_id = raw_id = name = biotype = ""
    for item in attributes.split(";"):
        key, _, value = item.partition("=")
        if key == "gene_id":
            gene_id = value
        elif key == "Dbxref" and (match := GENE_ID.search(value)):
            gene_id = match.group()[7:]
        elif key == "ID":
            raw_id = value
        elif key == "Name":
            name = value
        elif key in ("biotype", "gene_biotype"):
            biotype = value
    if not gene_id and id_fallback:
        gene_id = re.sub(r"^[^:]*:", "", raw_id, count=1)
    return unquote(gene_id), unquote(name), unquote(biotype)


def primary_seqids(report: Path) -> set[str]:
    """Return the names of sequences that are not alternate loci or patches."""
    names = set()
    with open(report, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            field = line.rstrip("\n").split("\t")
            if len(field) > 6 and field[1] not in SKIPPED_ROLES:
                names.update((field[0], field[4], field[6]))
            if len(field) > 6 and field[1] == "assembled-molecule":
                names.add(field[2])
    return names


def bridge_ids(ref: dict, pattern: re.Pattern) -> dict[str, str]:
    """Return the IDs a RefSeq annotation gives its GeneIDs."""
    ids: dict[str, str] = {}
    for line in read_lines(ref["files"]["annotation"]):
        if (gene_id := GENE_ID.search(line)) and (match := pattern.search(line)):
            ids.setdefault(gene_id.group(), match.group())
    return ids


def build(bundle: str, manifest: dict, out: Path) -> None:
    references = manifest["references"]
    ref = references[bundle]
    files = ref["files"]
    members = ref["members"]
    mito = ref.get("mito")
    categories = list(ref["categories"])
    if "mito" in categories and not mito:
        raise SystemExit(f"{bundle} has no mito sequence")

    pattern = None
    xref: dict[str, set[str]] = {}
    ids: dict[str, set[str]] = {}
    for category in categories:
        if category == "mito":
            continue
        if members == "blast":
            path = ROOT / "blast" / bundle / f"{category}.tsv"
            ids[category] = {row[0] for row in read_tsv(path)}
        else:
            path = truth_path(members, category)
            pattern = re.compile(manifest["members"][members]["pattern"])
            xref[category] = {row[0] for row in read_tsv(path)}
    primary = set()
    if xref:
        primary = primary_seqids(local_path(files["assembly_report"]))
        # Some assembly reports leave out the organelles. Their genes still count.
        primary |= {mito, ref.get("plastid")} - {None}

    linked: dict[str, str] = {}
    if bridge := ref.get("xref_bridge"):
        linked = bridge_ids(references[bridge], pattern)

    def wants(category: str, gene_id: str, seqid: str) -> bool:
        if category == "mito":
            return seqid == mito
        return gene_id in ids[category]

    rows: dict[str, list[tuple]] = {category: [] for category in categories}
    # Primary genes of xref categories wait for the IDs on other lines.
    pending: list[str] = []
    gtf: dict[str, dict[str, list]] = {category: {} for category in categories}
    for line in read_lines(files["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9:
            continue
        seqid, kind, attributes = field[0], field[2], field[8]
        gene_id = target_gene(kind, attributes)
        if not gene_id and attributes.startswith('gene_id "'):
            gene_id = GTF_ID.search(attributes).group(1)
        if gene_id:
            for category in categories:
                if category in xref or not wants(category, gene_id, seqid):
                    continue
                gene = gtf[category].setdefault(gene_id, [gene_id, None, None])
                if gene[1] is None and (match := GTF_NAME.search(attributes)):
                    gene[1] = match.group(1)
                if gene[2] is None and (match := GTF_BIOTYPE.search(attributes)):
                    gene[2] = match.group(1)
            continue
        if kind not in GENE_TYPES:
            if pattern and (gene_id := GENE_ID.search(attributes)):
                if match := pattern.search(attributes):
                    linked.setdefault(gene_id.group(), match.group())
            continue
        if xref and seqid in primary:
            pending.append(attributes)
        gene = None
        for category in categories:
            if category in xref:
                continue
            gene = gene or gff3_gene(attributes, True)
            if wants(category, gene[0], seqid):
                rows[category].append(gene)

    for attributes in pending:
        if match := pattern.search(attributes):
            xref_id = match.group()
        elif gene_id := GENE_ID.search(attributes):
            xref_id = linked.get(gene_id.group())
        elif match := NCBI_GENE.search(attributes):
            xref_id = linked.get("GeneID:" + match.group(1))
        else:
            continue
        gene = None
        for category, wanted in xref.items():
            if xref_id in wanted:
                gene = gene or gff3_gene(attributes, False)
                rows[category].append(gene)

    for category in categories:
        genes = rows[category] + [
            [value or "" for value in gene] for gene in gtf[category].values()
        ]
        path = out / bundle / f"{category}.tsv"
        print(f"{path}: {write_tsv(path, HEADER, genes)} genes")
