# /// script
# requires-python = ">=3.10"
# dependencies = ["ruamel.yaml>=0.18"]
# ///
"""Refresh the member snapshots of one source.

A snapshot lists the members of one category. Each category of
references.yaml that has HGNC groups gets one snapshot from each source.
Run the steps in this order: hgnc, mgi, zfin, flybase, wormbase, sgd,
build.py, blast, and build.py again.

sources:
  hgnc   Writes hgnc/CATEGORY.tsv from the HGNC REST API. It holds every
         member of the category's HGNC groups. That includes
         pseudogenes. The locus_type column holds the HGNC locus type.
  mgi    Writes mgi/CATEGORY.tsv from the HGNC REST API. Each human
         member contributes the MGI IDs in its mgd_id field. One mouse
         gene can come from several human genes. Each pair gets its own
         row.
  zfin   Writes zfin/CATEGORY.tsv from the Alliance orthology file in
         raw/. It reads hgnc/. Every pair of a human member with a
         zebrafish gene is kept. The last four columns are the Alliance
         support counts and best-score flags. The flags are read from
         the human side. It skips the categories that no zfin
         reference uses.
  flybase
         Writes flybase/CATEGORY.tsv the same way for fly genes.
  wormbase
         Writes wormbase/CATEGORY.tsv the same way for worm genes.
  sgd    Writes sgd/CATEGORY.tsv the same way for yeast genes.
  blast  Writes blast/BUNDLE/CATEGORY.tsv for each bundle whose members
         are blast. It reads the human lists in bundles/. Build those
         first.

The blast search runs blastp twice with an e-value of at most 1e-5. The
human members are searched against the bundle's proteins. Each protein
they hit is searched against all human proteins. A gene is kept when its
best human hit is a member. It is also kept when its best member hit M
and its best hit T are in-paralogs. That holds when M scores higher
against T than the gene does. M and T then duplicated after human and
the other species split. The gene is co-orthologous to both.

environment:
  BLAST_BIN  The BLAST+ directory. Set it when blastp is not on the PATH.
  THREADS    The number of BLAST threads. The default is 4.

examples:
  uv run scripts/members.py hgnc
  BLAST_BIN=/usr/local/ncbi/blast/bin THREADS=8 uv run scripts/members.py blast
"""

import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
from collections.abc import Iterator
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import (
    ERRORS,
    ROOT,
    load_manifest,
    local_path,
    parser,
    read_lines,
    read_tsv,
    write_tsv,
)

HGNC_GROUP = "https://rest.genenames.org/fetch/gene_group_id/{}"
PROTEIN_CODING = "gene with protein product"
GENE_ID = re.compile(r"GeneID:[0-9]+")
READTHROUGH = re.compile(r"description=[^;]* readthrough(;|$)")
PROTEIN_ID = re.compile(r"protein_id=[^;]+")
EVALUE = "1e-5"
BLAST_FIELDS = "6 qseqid sseqid pident length evalue bitscore"


def number(identifier: str) -> int:
    """Return the number of an ID such as HGNC:4823."""
    return int(identifier.split(":")[-1])


def hgnc_group(group: int) -> list[dict]:
    """Return the HGNC records of a gene group."""
    request = urllib.request.Request(
        HGNC_GROUP.format(group), headers={"Accept": "application/json"}
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)["response"]["docs"]


def hgnc_members(groups: list[int]) -> list[tuple[str, str, str]]:
    """Return hgnc_id, symbol, and locus_type of every group member."""
    members = {}
    for group in groups:
        for doc in hgnc_group(group):
            members.setdefault(
                doc["hgnc_id"], (doc["hgnc_id"], doc["symbol"], doc["locus_type"])
            )
    return [members[key] for key in sorted(members, key=number)]


def mgi_members(groups: list[int]) -> list[tuple[str, str]]:
    """Return every pair of an MGI ID and the HGNC ID it comes from."""
    pairs = {
        (mgi, doc["hgnc_id"])
        for group in groups
        for doc in hgnc_group(group)
        for mgi in doc.get("mgd_id", [])
    }
    return sorted(pairs, key=lambda pair: (number(pair[0]), number(pair[1])))


def alliance_members(
    orthology: Path, taxid: int, members: set[str]
) -> tuple[str, list[tuple]]:
    """Return the ID column and the orthologs of members in one species."""
    taxon = f"NCBITaxon:{taxid}"
    column = ""
    rows = set()
    with gzip.open(orthology, "rt", encoding="utf-8", errors=ERRORS) as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("Gene1ID"):
                continue
            field = line.rstrip("\n").split("\t")
            if field[0] in members and field[6] == taxon:
                human, other, best, rev = field[0], field[4], field[11], field[12]
            elif field[4] in members and field[2] == taxon:
                human, other, best, rev = field[4], field[0], field[12], field[11]
            else:
                continue
            prefix = other.split(":")[0]
            # MGI IDs keep their prefix. The others drop it.
            gene = other if prefix == "MGI" else other[len(prefix) + 1 :]
            column = column or prefix.lower() + "_id"
            rows.add((gene, human, field[9], field[10], best, rev))
    return column, sorted(rows, key=lambda row: "\t".join(row))


def proteome(ref: dict) -> dict[str, str]:
    """Return the longest protein of each gene of a reference.

    The gene IDs match those of build.py. RefSeq links a protein to its
    GeneID on the CDS lines of the GFF3. RefSeq readthrough genes are left
    out. Each fuses two genes and would outscore both of them. Ensembl
    names the gene in each header. GHOST names a transcript. Its gene is
    the part before ".v". Stop codons are removed. Most sources mark them
    with "*". GHOST KH marks them with "+".
    """
    source = ref["annotation"]["source"]
    gene_of = {}
    if source == "RefSeq":
        readthrough = set()
        pairs = set()
        for line in read_lines(ref["files"]["annotation"]):
            field = line.rstrip("\n").split("\t")
            if len(field) < 9 or not (match := GENE_ID.search(field[8])):
                continue
            gene = match.group()[7:]
            if field[2] == "gene" and READTHROUGH.search(field[8]):
                readthrough.add(gene)
            elif field[2] == "CDS" and gene not in readthrough:
                if protein := PROTEIN_ID.search(field[8]):
                    pairs.add((protein.group()[11:], gene))
        gene_of = dict(sorted(pairs, key=lambda pair: "\t".join(pair)))

    def gene_name(header: str) -> str:
        words = header.split()
        first = words[0] if words else ""
        if source == "RefSeq":
            return gene_of.get(first, "")
        if source == "Ensembl":
            match = re.search(r"gene:[^ ]+", header)
            return re.sub(r"\.[0-9]+$", "", match.group()[5:]) if match else ""
        return re.sub(r"\.v[0-9].*$", "", first, count=1)

    best: dict[str, str] = {}
    gene, chunks = "", []

    def flush() -> None:
        sequence = re.sub(r"[*+]", "", "".join(chunks))
        if gene and len(sequence) > len(best.get(gene, "")):
            best[gene] = sequence

    for line in read_lines(ref["files"]["proteins"]):
        line = line.rstrip("\n")
        if line.startswith(">"):
            flush()
            gene, chunks = gene_name(line[1:]), []
        else:
            chunks.append(line)
    flush()
    return best


class Blast:
    """Run BLAST+ programs on protein sets in a scratch directory."""

    def __init__(self, work: Path) -> None:
        self.work = work
        self.bin = os.environ.get("BLAST_BIN", "")
        self.threads = os.environ.get("THREADS", "4")
        self.env = {**os.environ, "BLAST_USAGE_REPORT": "false"}

    def program(self, name: str) -> str:
        return str(Path(self.bin) / name) if self.bin else name

    def fasta(self, name: str, proteins: dict[str, str], ids=None) -> Path:
        path = self.work / f"{name}.fa"
        with open(path, "w", encoding="utf-8", errors=ERRORS) as handle:
            for gene, sequence in proteins.items():
                if ids is None or gene in ids:
                    handle.write(f">{gene}\n{sequence}\n")
        return path

    def database(self, name: str, proteins: dict[str, str]) -> Path:
        path = self.work / name
        subprocess.run(
            [self.program("makeblastdb"), "-in", self.fasta(name, proteins)]
            + ["-dbtype", "prot", "-out", path],
            check=True,
            stdout=subprocess.DEVNULL,
            env=self.env,
        )
        return path

    def search(self, query: Path, database: Path) -> Iterator[list[str]]:
        result = subprocess.run(
            [self.program("blastp"), "-query", query, "-db", database]
            + ["-evalue", EVALUE, "-max_target_seqs", "50"]
            + ["-num_threads", self.threads, "-outfmt", BLAST_FIELDS],
            check=True,
            capture_output=True,
            text=True,
            env=self.env,
        )
        for line in result.stdout.splitlines():
            yield line.split("\t")


def score(value: float) -> str:
    """Format a bitscore. A whole number gets no decimal point."""
    return str(int(value)) if value == int(value) else f"{value:.6g}"


def reciprocal(
    blast: Blast,
    members: dict[str, str],
    human: dict[str, str],
    human_db: Path,
    target: dict[str, str],
    target_db: Path,
) -> list[tuple]:
    """Return the target genes whose best human hits include a member."""
    query = blast.fasta("members", human, members)
    candidates = {hit[1] for hit in blast.search(query, target_db)}
    query = blast.fasta("candidates", target, candidates)
    reverse = sorted(
        blast.search(query, human_db),
        key=lambda hit: (hit[0], -float(hit[5]), "\t".join(hit)),
    )

    best = []
    seen = set()
    top: dict[str, list[str]] = {}
    for hit in reverse:
        top.setdefault(hit[0], hit)
        if hit[0] not in seen and hit[1] in members:
            seen.add(hit[0])
            best.append(hit + top[hit[0]][1:2] + top[hit[0]][5:6])

    rivals = {row[1] for row in best if row[1] != row[6]}
    paralogs: dict[tuple[str, str], float] = {}
    if rivals:
        query = blast.fasta("rivals", human, rivals)
        for hit in blast.search(query, human_db):
            pair = (hit[0], hit[1])
            paralogs[pair] = max(paralogs.get(pair, float("-inf")), float(hit[5]))

    rows = []
    for gene, member, pident, length, evalue, bits, top_gene, top_bits in best:
        paralog = ""
        if member != top_gene:
            pair_score = paralogs.get((member, top_gene))
            if pair_score is None or pair_score <= float(top_bits):
                continue
            paralog = score(pair_score)
        rows.append(
            (gene, member, members[member], pident, length, evalue, bits)
            + (top_gene, top_bits, paralog)
        )
    return rows


BLAST_HEADER = (
    "gene_id",
    "human_gene_id",
    "human_Name",
    "pident",
    "length",
    "evalue",
    "bitscore",
    "best_human_gene_id",
    "best_bitscore",
    "paralog_bitscore",
)


def refresh_blast(manifest: dict, categories: list[str]) -> None:
    references = manifest["references"]
    human_bundle = manifest["blast"]["human"]
    human = proteome(references[human_bundle])
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as scratch:
        blast = Blast(Path(scratch))
        human_db = blast.database("human", human)
        for bundle, ref in references.items():
            if ref["members"] != "blast":
                continue
            target = proteome(ref)
            target_db = blast.database("target", target)
            for category in ref["categories"]:
                if category not in categories:
                    continue
                path = ROOT / "bundles" / human_bundle / f"{category}.tsv"
                members = {row[0]: row[1] for row in read_tsv(path)}
                rows = reciprocal(blast, members, human, human_db, target, target_db)
                out = ROOT / "blast" / bundle / f"{category}.tsv"
                write_tsv(out, BLAST_HEADER, rows)
                print(out)


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "source",
        choices=["hgnc", "mgi", "zfin", "flybase", "wormbase", "sgd", "blast"],
        metavar="SOURCE",
        help="One of hgnc, mgi, zfin, flybase, wormbase, sgd, or blast. Each "
        "is described below.",
    )
    args = cli.parse_args()
    manifest = load_manifest()
    groups = {
        name: list(category["hgnc_groups"])
        for name, category in manifest["categories"].items()
        if "hgnc_groups" in category
    }

    if args.source == "blast":
        refresh_blast(manifest, list(groups))
        return
    if args.source not in ("hgnc", "mgi"):
        used = {
            category
            for ref in manifest["references"].values()
            if ref["members"] == args.source
            for category in ref["categories"]
        }
        groups = {name: ids for name, ids in groups.items() if name in used}
    for category, ids in groups.items():
        out = ROOT / args.source / f"{category}.tsv"
        if args.source == "hgnc":
            write_tsv(out, ("hgnc_id", "symbol", "locus_type"), hgnc_members(ids))
        elif args.source == "mgi":
            write_tsv(out, ("mgi_id", "hgnc_id"), mgi_members(ids))
        else:
            (taxid,) = {
                ref["taxid"]
                for ref in manifest["references"].values()
                if ref["members"] == args.source
            }
            members = {row[0] for row in read_tsv(ROOT / "hgnc" / f"{category}.tsv")}
            orthology = local_path(manifest["resources"]["alliance_orthology"])
            column, rows = alliance_members(orthology, taxid, members)
            header = (column, "hgnc_id", "AlgorithmsMatch", "OutOfAlgorithms")
            write_tsv(out, header + ("IsBestScore", "IsBestRevScore"), rows)
        print(out)


if __name__ == "__main__":
    main()
