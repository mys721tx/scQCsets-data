# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the scanpy symbol rules with the lists.

scripts/benchmark.py describes the rules, the passes, and the output.
"""

import re
from collections import Counter
from pathlib import Path

from .build import (
    GENE_TYPES,
    GTF_BIOTYPE,
    GTF_ID,
    GTF_NAME,
    gff3_gene,
    primary_seqids,
    target_gene,
)
from .common import ROOT, local_path, read_lines, read_tsv

BUNDLES = ROOT / "bundles"
RETRO = ROOT / "retro"
OUT = ROOT / "benchmark"
SPECIES = ROOT / "survey" / "species.tsv"

# The rules of the scanpy tutorial.
RULES = {
    "mito": r"^MT-",
    "ribosomal": r"^RP[SL]",
    "hemoglobin": r"^HB[^(P)]",
}
VARIANTS = ("literal", "insensitive")
PATTERNS = {
    (category, variant): re.compile(rule, 0 if variant == "literal" else re.I)
    for category, rule in RULES.items()
    for variant in VARIANTS
}

# Symbols that stand in for a missing name. A run of five digits marks
# LOC123456, Ensembl IDs, locus tags such as AT1G01100, GenBank accessions,
# and zebrafish clone names such as zgc:110286.
PLACEHOLDER = re.compile(r"^LOC[0-9]+$|[0-9]{5,}")
# Pseudogene names such as RPL13AP17, RPLP0P2, and Rpl13a-ps1.
PSEUDO_NAME = re.compile(r"([0-9][A-Z]?|P[0-9])P[0-9]+$|-ps[0-9]*$", re.I)
# Antisense, divergent, intronic, and overlapping transcripts.
ANTISENSE = re.compile(r"-(AS|DT|IT|OT)[0-9]*$|-antisense", re.I)
# Two gene names joined by a hyphen, such as RPL17-C18orf32.
READTHROUGH = re.compile(r"^[^-]+-[^-]{3,}$")
# Paralogs and retrogenes named after a family, such as Rpl35rt and Rpl27l2.
LIKE = re.compile(r"^RP[SL][0-9A-Z]*?(L[0-9]*|RT|RG[0-9]*|LIKE[0-9]*)$", re.I)
KINASE = re.compile(r"^RPS6K", re.I)

GENE_HEADER = ("category", "variant", "side", "group", "gene_id", "symbol", "biotype")
LIST_HEADER = (
    "bundle",
    "clade",
    "category",
    "genes",
    "pseudogenes",
    "named",
    "literal",
    "insensitive",
    "retro",
    "retro_matched",
)


def is_pseudogene(biotype: str) -> bool:
    """Return whether a biotype names a pseudogene, as the library does."""
    return "pseudogene" in biotype.lower()


def symbol(gene_id: str, name: str) -> str:
    """Return the var_name a count matrix gives a gene.

    Cell Ranger and most others use the name and fall back to the ID.
    """
    return name or gene_id


def named(gene_id: str, name: str) -> bool:
    """Return whether a gene has a symbol that a rule could match."""
    return bool(name) and name != gene_id and not PLACEHOLDER.search(name)


def matches(category: str, variant: str, name: str) -> bool:
    return bool(PATTERNS[category, variant].search(name))


def regex_group(name: str, organelle: bool) -> str:
    """Name the kind of gene a rule matches outside the list.

    organelle says the gene lies on the mito or plastid sequence.
    """
    if organelle:
        return "organelle"
    if PSEUDO_NAME.search(name):
        return "pseudogene_name"
    if ANTISENSE.search(name):
        return "antisense"
    if READTHROUGH.match(name):
        return "readthrough"
    if KINASE.match(name):
        return "kinase"
    if LIKE.match(name):
        return "like"
    return "other"


def list_group(category: str, variant: str, gene_id: str, name: str) -> str:
    """Name the reason a rule misses a member of the list."""
    if not named(gene_id, name):
        return "unnamed"
    if variant == "literal" and matches(category, "insensitive", name):
        return "case"
    return "other"


def clades() -> dict[str, str]:
    """Return the clade of each species of survey/species.tsv.

    The keys are the species taxid and the species name.
    """
    if not SPECIES.exists():
        return {}
    table = {}
    for row in read_tsv(SPECIES):
        table[row[0]] = table[row[1]] = row[2]
    return table


def clade(ref: dict, table: dict[str, str]) -> str:
    """Return the clade of a reference.

    A subspecies such as Canis lupus familiaris falls back to its species.
    """
    found = table.get(str(ref.get("taxid")))
    if found is None:
        found = table.get(" ".join(ref.get("organism", "").split()[:2]), "")
    return found


def members(bundle: str, category: str) -> list[list[str]]:
    """Return the rows of a list, or none when the bundle lacks it."""
    path = BUNDLES / bundle / f"{category}.tsv"
    return read_tsv(path) if path.exists() else []


def retro_calls(bundle: str, category: str) -> set[str]:
    """Return the members of a list that retro.py calls retrocopies."""
    path = RETRO / bundle / f"{category}.tsv"
    if not path.exists():
        return set()
    return {row[0] for row in read_tsv(path) if row[-1] in ("processed", "partial")}


def list_rows(bundle: str, ref: dict, table: dict[str, str]) -> list[tuple]:
    """Return one row for each rule category of a bundle's lists.

    The counts after genes leave out pseudogenes by biotype.
    """
    rows = []
    for category in RULES:
        genes = members(bundle, category)
        if not genes:
            continue
        kept = [row for row in genes if not is_pseudogene(row[2])]
        retro = retro_calls(bundle, category)
        hits = {
            variant: {
                row[0] for row in kept if matches(category, variant, symbol(*row[:2]))
            }
            for variant in VARIANTS
        }
        rows.append(
            (
                bundle,
                clade(ref, table),
                category,
                len(genes),
                len(genes) - len(kept),
                sum(named(*row[:2]) for row in kept),
                len(hits["literal"]),
                len(hits["insensitive"]),
                len(retro & {row[0] for row in kept}),
                len(retro & hits["insensitive"]),
            )
        )
    return rows


def has_annotation(ref: dict) -> bool:
    return local_path(ref["files"]["annotation"]).exists()


def gene_table(ref: dict) -> dict[str, tuple[str, str, str]]:
    """Return the name, biotype, and sequence of every gene of an annotation.

    The genes come out as build.py reads them. Curated bundles keep only
    the primary assembly and the organelles.
    """
    files = ref["files"]
    primary: set[str] | None = None
    if ref["members"] != "blast" and "assembly_report" in files:
        report = local_path(files["assembly_report"])
        if report.exists():
            primary = primary_seqids(report)
            primary |= {ref.get("mito"), ref.get("plastid")} - {None}
    genes: dict[str, tuple[str, str, str]] = {}
    for line in read_lines(files["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9 or (primary is not None and field[0] not in primary):
            continue
        seqid, kind, attributes = field[0], field[2], field[8]
        gene_id = target_gene(kind, attributes)
        if not gene_id and attributes.startswith('gene_id "'):
            gene_id = GTF_ID.search(attributes).group(1)
            name, biotype, _ = genes.get(gene_id, ("", "", ""))
            if not name and (match := GTF_NAME.search(attributes)):
                name = match.group(1)
            if not biotype and (match := GTF_BIOTYPE.search(attributes)):
                biotype = match.group(1)
            genes[gene_id] = (name, biotype, seqid)
        elif gene_id:
            genes.setdefault(gene_id, ("", "", seqid))
        elif kind in GENE_TYPES:
            gene_id, name, biotype = gff3_gene(attributes, True)
            genes.setdefault(gene_id, (name, biotype, seqid))
    return genes


def universe_rows(bundle: str, ref: dict) -> list[tuple]:
    """Return every gene a rule or a list marks in a bundle's annotation.

    Pseudogenes by biotype are left out on both sides. side is both,
    regex, or list. group says why a gene lies on one side only.
    """
    genes = gene_table(ref)
    organelles = {ref.get("mito"), ref.get("plastid")} - {None}
    rows = []
    for category in RULES:
        listed = {row[0]: row for row in members(bundle, category)}
        if not listed:
            continue
        retro = retro_calls(bundle, category)
        kept = {
            gene_id: value
            for gene_id, value in genes.items()
            if not is_pseudogene(value[1])
        }
        # A list gene missing from the table still counts, with its own fields.
        for gene_id, row in listed.items():
            if gene_id not in genes and not is_pseudogene(row[2]):
                kept[gene_id] = (row[1], row[2], "")
        for variant in VARIANTS:
            for gene_id, (name, biotype, seqid) in kept.items():
                var_name = symbol(gene_id, name)
                hit = matches(category, variant, var_name)
                if gene_id in listed:
                    if hit:
                        side, group = "both", "retro" if gene_id in retro else ""
                    else:
                        side = "list"
                        group = list_group(category, variant, gene_id, name)
                elif hit:
                    side, group = "regex", regex_group(var_name, seqid in organelles)
                else:
                    continue
                rows.append(
                    (category, variant, side, group, gene_id, var_name, biotype)
                )
    return rows


SUMMARY_COUNTS = (
    "both",
    "regex",
    "list",
    "regex_pseudogene_name",
    "regex_antisense",
    "regex_readthrough",
    "regex_kinase",
    "regex_like",
    "regex_organelle",
    "regex_other",
    "list_unnamed",
    "list_case",
    "list_other",
    "both_retro",
)
SUMMARY_HEADER = ("bundle", "clade", "category", "variant", *SUMMARY_COUNTS)


def summarize(bundle: str, clade_name: str, path: Path) -> list[tuple]:
    """Count the sides and groups of one bundle's gene file."""
    counts: Counter = Counter()
    keys = set()
    for category, variant, side, group, *_ in read_tsv(path):
        keys.add((category, variant))
        counts[category, variant, side] += 1
        if group:
            counts[category, variant, f"{side}_{group}"] += 1
    return [
        (
            bundle,
            clade_name,
            category,
            variant,
            *(counts[category, variant, name] for name in SUMMARY_COUNTS),
        )
        for category, variant in sorted(keys)
    ]
