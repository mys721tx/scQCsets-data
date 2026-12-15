# SPDX-License-Identifier: GPL-3.0-or-later
"""Score the BLAST path of reciprocal under each of its rules.

scripts/accuracy.py describes the benchmarks.
"""

import csv
import gzip
import os
from collections.abc import Iterable
from pathlib import Path

from .common import RAW, ROOT, read_lines, read_tsv, write_tsv
from .members import (
    FORWARD_TARGETS,
    Blast,
    Rules,
    drop_plastid,
    fasta,
    gene_residues,
    keyed,
    organelle_genes,
    reciprocal,
    reference_directory,
    search_reference,
    shared_human,
    shared_proteome,
)

OUT = RAW / "accuracy"
CATEGORIES = ("ribosomal", "mito_ribosomal", "hemoglobin")
# The seven species that VGNC names genome-wide.
VGNC_TAXA = {9913, 9598, 9796, 9615, 9544, 9823, 9685}
OUTGROUPS = ("cyanobacterium", "alphaproteobacterium")

# Each variant is one setting of reciprocal. The first one is the setting
# the snapshots use. Each approach gets its own block.
BASELINE = "paralog"
VARIANTS: dict[str, Rules] = {
    "paralog": Rules(),
    # Tie rules
    "member": Rules(tie="member"),
    "nonmember": Rules(tie="nonmember"),
    "paralog_1pct": Rules(tolerance=0.01),
    "paralog_2pct": Rules(tolerance=0.02),
    "paralog_5pct": Rules(tolerance=0.05),
    # Coverage
    "inparanoid": Rules(tie="member", coverage="inparanoid"),
    "oma": Rules(tie="member", coverage="oma"),
    # Rank
    "normalized": Rules(tie="member", rank="normalized"),
    "distance": Rules(tie="member", rank="distance"),
    "distance_oma": Rules(tie="member", rank="distance", coverage="oma"),
    # Chimeras
    "chimera": Rules(tie="member", chimera=True),
    # Combinations
    "paralog_oma": Rules(coverage="oma"),
    "paralog_inparanoid": Rules(coverage="inparanoid"),
    "paralog_chimera": Rules(chimera=True),
    "paralog_inparanoid_chimera": Rules(coverage="inparanoid", chimera=True),
}

SCORE_HEADER = (
    "benchmark",
    "bundle",
    "taxid",
    "category",
    "variant",
    "predicted",
    "truth",
    "tp",
    "fp",
    "fn",
    "contradicted",
)
GENE_HEADER = (
    "benchmark",
    "bundle",
    "category",
    "variant",
    "gene_id",
    "protein_id",
    "member",
    "member_name",
    "bitscore",
    "status",
)


class Length:
    """A stand-in for a sequence that keeps only its length."""

    def __init__(self, size: int) -> None:
        self.size = size

    def __len__(self) -> int:
        return self.size


class Replay:
    """Answer the searches of reciprocal from recorded hits.

    tables maps a query name to its hits, or a query name and database to
    them. A search returns the hits of the proteins the last fasta call
    of that name asked for.
    """

    def __init__(self, tables: dict) -> None:
        self.tables = tables
        self.asked: dict[str, set[str] | None] = {}

    def fasta(self, name: str, proteins: dict, ids=None) -> str:
        self.asked[name] = set(ids) if ids is not None else None
        return name

    def search(self, query: str, database, targets=None, dbsize=None) -> list:
        hits = self.tables.get((query, str(database)), self.tables.get(query, []))
        ids = self.asked.get(query)
        return [hit for hit in hits if ids is None or hit[0] in ids]


def members_of(bundle: str, category: str) -> dict[str, str]:
    """Return the members of a category of a curated bundle by gene ID."""
    path = ROOT / "bundles" / bundle / f"{category}.tsv"
    return {row[0]: row[1] for row in read_tsv(path)}


def categories(ref: dict, manifest: dict) -> list[str]:
    """Return the categories of a bundle that BLAST can search."""
    human = manifest["references"][manifest["blast"]["human"]]["categories"]
    return [name for name in CATEGORIES if name in ref["categories"] and name in human]


def reference_of(manifest: dict, bundle: str, category: str) -> str:
    """Return the bundle whose members the benchmark searches.

    A curated bundle searches human. It cannot be its own reference. Any
    other bundle searches the reference that its snapshot searches.
    """
    ref = manifest["references"][bundle]
    if benchmark_of(ref) == "loo":
        return manifest["blast"]["human"]
    return search_reference(ref, category, manifest)


def slug(bundle: str) -> str:
    return bundle.replace("/", "_")


def bundle_dir(bundle: str) -> Path:
    return OUT / bundle


def write_hits(path: Path, hits: Iterable[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(f"{path.name}.{os.getpid()}.part")
    with gzip.open(part, "wt", encoding="utf-8") as handle:
        for hit in hits:
            handle.write("\t".join(hit) + "\n")
    part.rename(path)


def read_hits(path: Path) -> list[list[str]]:
    if not path.exists():
        return []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n").split("\t") for line in handle]


class References:
    """Load each search reference and its rivals once.

    The rivals are the hits of every member of the reference against the
    reference. They are recorded once in raw/accuracy/rivals/.
    """

    def __init__(self, manifest: dict, human_db: Path, blast: Blast | None) -> None:
        self.manifest = manifest
        self.human_db = human_db
        self.blast = blast
        self.loaded: dict[str, tuple[dict[str, str], Path]] = {}

    def get(self, bundle: str) -> tuple[dict[str, str], Path]:
        if bundle not in self.loaded:
            if bundle == self.manifest["blast"]["human"]:
                found = shared_human(self.human_db, self.manifest)
            else:
                directory = reference_directory(self.human_db, bundle)
                found = shared_proteome(directory, self.manifest, bundle, "reference")
            self.loaded[bundle] = found
            path = rivals_path(bundle)
            if self.blast and not path.exists():
                wanted = set()
                ref = self.manifest["references"][bundle]
                for category in CATEGORIES:
                    if category in ref["categories"]:
                        wanted |= set(members_of(bundle, category))
                query = self.blast.fasta("rivals", found[0], wanted)
                write_hits(path, self.blast.search(query, found[1]))
        return self.loaded[bundle]


def rivals_path(bundle: str) -> Path:
    return OUT / "rivals" / f"{slug(bundle)}.tsv.gz"


def search_bundle(
    blast: Blast,
    manifest: dict,
    bundle: str,
    references: References,
    outgroups: dict[str, Path],
) -> None:
    """Record every BLAST answer that reciprocal needs for one bundle.

    The forward search runs once per category. The reverse search runs
    once per reference for the candidates of its categories. A plastid
    bundle that searches human also searches the outgroups. The file done
    marks a bundle whose searches all ended.
    """
    ref = manifest["references"][bundle]
    out = bundle_dir(bundle)
    target, gene_of, protein_of = keyed(ref)
    target_db = blast.database("target", target)
    dbsize = gene_residues(target, gene_of)
    candidates: dict[str, set[str]] = {}
    chosen = []
    for category in categories(ref, manifest):
        reference = reference_of(manifest, bundle, category)
        proteins, _ = references.get(reference)
        query = blast.fasta("members", proteins, members_of(reference, category))
        hits = list(blast.search(query, target_db, FORWARD_TARGETS, dbsize))
        write_hits(out / f"forward-{category}.tsv.gz", hits)
        candidates.setdefault(reference, set()).update(hit[1] for hit in hits)
        chosen.append((category, reference))
    for reference, keys in candidates.items():
        _, database = references.get(reference)
        query = blast.fasta("candidates", target, keys)
        write_hits(
            out / f"reverse-{slug(reference)}.tsv.gz", blast.search(query, database)
        )
        if ref.get("plastid") and reference == manifest["blast"]["human"]:
            for name, outgroup in outgroups.items():
                write_hits(out / f"{name}.tsv.gz", blast.search(query, outgroup))
            located = organelle_genes(ref)
            write_tsv(out / "organelles.tsv", ("gene_id", "seqid"), located.items())
    every = set().union(*candidates.values()) if candidates else set()
    rows = [
        (key, gene_of[key], protein_of[key], str(len(target[key])))
        for key in sorted(every, key=lambda key: int(key[1:]))
    ]
    write_tsv(out / "proteins.tsv", ("key", "gene_id", "protein_id", "length"), rows)
    write_tsv(out / "references.tsv", ("category", "reference"), chosen)
    (out / "done").touch()


def outgroup_databases(blast: Blast, manifest: dict) -> dict[str, Path]:
    """Build the BLAST databases of the outgroups."""
    resources = manifest["resources"]
    return {
        name: blast.database(name, fasta(resources[manifest["blast"][name]]))
        for name in OUTGROUPS
    }


def replay_bundle(
    manifest: dict, bundle: str, references: References
) -> dict[tuple[str, str], list[tuple]]:
    """Return the rows of every category and variant of one bundle."""
    ref = manifest["references"][bundle]
    out = bundle_dir(bundle)
    proteins = read_tsv(out / "proteins.tsv")
    target = {row[0]: Length(int(row[3])) for row in proteins}
    gene_of = {row[0]: row[1] for row in proteins}
    protein_of = {row[0]: row[2] for row in proteins}
    human = manifest["blast"]["human"]
    found = {}
    for category, reference in read_tsv(out / "references.tsv"):
        tables: dict = {
            "members": read_hits(out / f"forward-{category}.tsv.gz"),
            "candidates": read_hits(out / f"reverse-{slug(reference)}.tsv.gz"),
            "rivals": read_hits(rivals_path(reference)),
        }
        plastid = ref.get("plastid") and reference == human
        located = None
        if plastid:
            located = dict(read_tsv(out / "organelles.tsv"))
            for name in OUTGROUPS:
                tables[("kept", name)] = read_hits(out / f"{name}.tsv.gz")
        reference_proteins, _ = references.get(reference)
        members = members_of(reference, category)
        for variant, rules in VARIANTS.items():
            blast = Replay(tables)
            rows = reciprocal(
                blast,
                members,
                reference_proteins,
                "reference",
                target,
                "target",
                gene_of,
                rules=rules,
            )
            if plastid:
                rows = drop_plastid(blast, rows, ref, target, list(OUTGROUPS), located)
            found[(category, variant)] = [
                (row[0], protein_of[row[1]], *row[2:]) for row in rows
            ]
    return found


def curated_truth(bundle: str, category: str) -> set[str] | None:
    """Return the protein-coding genes of a curated list."""
    path = ROOT / "bundles" / bundle / f"{category}.tsv"
    if not path.exists():
        return None
    return {row[0] for row in read_tsv(path) if row[2] == "protein_coding"}


def hgnc_ids(category: str) -> set[str]:
    """Return the HGNC IDs of the human members of a category."""
    return {
        row[1] for row in read_tsv(ROOT / "ground_truth" / "hgnc" / f"{category}.tsv")
    }


def vgnc_orthologs(manifest: dict, taxid: int, ensembl: bool) -> dict[str, set[str]]:
    """Return the HGNC orthologs of each VGNC gene of a species.

    A RefSeq bundle matches on the NCBI GeneID. An Ensembl bundle matches
    on the Ensembl gene ID.
    """
    entry = manifest["resources"]["vgnc_gene_set"]
    found: dict[str, set[str]] = {}
    reader = csv.DictReader(read_lines(entry), delimiter="\t")
    for row in reader:
        if row["taxon_id"] != str(taxid) or not row["hgnc_orthologs"]:
            continue
        gene = row["ensembl_gene_id"] if ensembl else row["ncbi_id"]
        if gene:
            found[gene] = set(row["hgnc_orthologs"].split("|"))
    return found


def benchmark_of(ref: dict) -> str:
    """Return the benchmark a bundle belongs to."""
    if ref["members"] != "blast":
        return "loo"
    if ref.get("taxid") in VGNC_TAXA:
        return "vgnc"
    return "impact"


def score_bundle(
    manifest: dict, bundle: str, found: dict[tuple[str, str], list[tuple]]
) -> tuple[list[tuple], list[tuple]]:
    """Score the rows of one bundle. Return the score and gene rows."""
    ref = manifest["references"][bundle]
    kind = benchmark_of(ref)
    vgnc = None
    if kind == "vgnc":
        source = ref["annotation"]["source"]
        vgnc = vgnc_orthologs(manifest, ref["taxid"], source.startswith("Ensembl"))
    scores, genes = [], []
    for (category, variant), rows in found.items():
        predicted = {row[0] for row in rows}
        truth: set[str] | None = None
        negative: set[str] = set()
        if kind == "loo":
            truth = curated_truth(bundle, category)
        elif vgnc is not None:
            members = hgnc_ids(category)
            truth = {gene for gene, ids in vgnc.items() if ids & members}
            negative = {gene for gene, ids in vgnc.items() if not ids & members}
        if truth is None:
            counts = (len(predicted), "", "", "", "", "")
        else:
            counts = (
                len(predicted),
                len(truth),
                len(predicted & truth),
                len(predicted - truth),
                len(truth - predicted),
                len(predicted & negative) if vgnc is not None else "",
            )
        scores.append((kind, bundle, ref.get("taxid"), category, variant) + counts)
        for row in rows:
            if truth is None:
                status = "predicted"
            elif row[0] in truth:
                status = "tp"
            elif row[0] in negative:
                status = "contradicted"
            else:
                status = "fp"
            genes.append(
                (kind, bundle, category, variant, row[0], row[1], row[2], row[3])
                + (row[7], status)
            )
        if truth is not None:
            for gene in sorted(truth - predicted):
                genes.append(
                    (kind, bundle, category, variant, gene, "", "", "", "", "fn")
                )
    return scores, genes


SENTINELS = ROOT / "benchmark" / "sentinels.tsv"
SENTINEL_HEADER = (
    "bundle",
    "category",
    "gene_id",
    "expected",
    "case",
    "variant",
    "found",
    "passes",
)


def sentinels() -> list[list[str]]:
    """Return the rows of the sentinel panel."""
    return read_tsv(SENTINELS)


def score_sentinels(
    bundle: str, found: dict[tuple[str, str], list[tuple]]
) -> list[tuple]:
    """Tell for each sentinel of a bundle and each variant whether it holds."""
    rows = []
    for panel_bundle, category, gene, expected, case in sentinels():
        if panel_bundle != bundle:
            continue
        for variant in VARIANTS:
            kept = gene in {row[0] for row in found.get((category, variant), [])}
            state = "kept" if kept else "dropped"
            rows.append(
                (bundle, category, gene, expected, case, variant, state)
                + (str(state == expected).lower(),)
            )
    return rows
