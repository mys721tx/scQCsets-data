# SPDX-License-Identifier: GPL-3.0-or-later
"""List the members of a bundle that look like retrocopies.

A retrocopy lacks the introns of its parent. Annotations often call such
copies protein coding. This script finds them to measure that gap. It
does not change the lists.

Each member's longest protein is aligned with DIAMOND --very-sensitive
to the human MANE Select protein of its family. The family is the human
gene of the member's row in blast/. Only bundles whose members are blast
have one. Other bundles are skipped.

The alignment places the member's intron positions on the human protein.
The human protein's intron positions come from the human annotation. A
human intron inside the aligned range, at least 10 residues from either
end, is kept when a member intron lies within 5 residues of it. It is
lost otherwise.

A member is called when it passes four tests.
  1. Its identity to the human protein is at least 50%.
  2. It covers at least 50% of the human protein.
  3. At least 50 residues are aligned, or it covers at least 80%.
  4. It loses at least two human introns.
The tests follow RetroScan and RetrogeneDB. The third allows for short
parents.

A member that also keeps a human intron is partial. Otherwise it is
processed.

A short parent may have only one intron away from the ends. A member
that loses that intron is processed when it keeps none, has no intron
the parent lacks, and covers at least 80% of the parent.

A member whose human gene has a single coding exon is never called. Such
a gene, such as RPL10L, is itself a retrogene.

The calls go to retro/BUNDLE/CATEGORY.tsv with one row for each called
member. The mito list is skipped. Its genes come from the mito sequence.

The bundle's annotation and proteins must be in raw/, as must those of
the human reference.

columns:
  gene_id, Name, biotype  The member, as in its list.
  human_gene_id, human_Name  Its family in blast/.
  identity  The fraction of aligned residues that match.
  coverage  The fraction of the human protein in the alignment.
  aligned  The number of human residues in the alignment.
  lost, kept  The human introns that are lost and kept.
  novel  The member introns that match no human intron.
  call  processed or partial.

environment:
  DIAMOND_BIN  The directory of diamond, when it is not on the PATH.
  THREADS  The number of DIAMOND threads. The default is 4.

examples:
  uv run scripts/retro.py GCA_000003025.6/RefSeq-106
  THREADS=8 uv run scripts/retro.py GCA_000003025.6/RefSeq-106 GCA_000003025.6/Ensembl-116
"""

import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

from Bio.SeqIO.FastaIO import SimpleFastaParser

sys.path.insert(0, str(Path(__file__).resolve().parent))

import members  # noqa: E402
from common import (
    ROOT,
    load_manifest,
    log,
    parser,
    read_lines,
    read_tsv,
    write_tsv,
)  # noqa: E402

END = 10
NEAR = 5
FULL = 0.8
IDENTITY = 0.5
COVERAGE = 0.5
ALIGNED = 50
SEARCH = 2
EVALUE = "1e-3"
OUT = ROOT / "retro"
HEADER = [
    "gene_id",
    "Name",
    "biotype",
    "human_gene_id",
    "human_Name",
    "identity",
    "coverage",
    "aligned",
    "lost",
    "kept",
    "novel",
    "call",
]
VERSION = re.compile(r"\.[0-9]+$")


def cds_exons(ref: dict, mane: bool = False) -> tuple[dict, dict]:
    """Return the CDS segment lengths of each protein in coding order.

    A protein is keyed by its protein_id. Ensembl CDS lines without one are
    keyed by their ID less the "CDS:" prefix. mane=True keeps only CDS
    lines tagged MANE Select on NC_ sequences.

    The second dict gives the GeneID of each RefSeq protein.
    """
    segments = defaultdict(list)
    gene_of = {}
    for line in read_lines(ref["files"]["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9 or field[2] != "CDS":
            continue
        attributes = dict(
            item.split("=", 1) for item in field[8].split(";") if "=" in item
        )
        if mane and (
            "MANE Select" not in unquote(attributes.get("tag", ""))
            or not field[0].startswith("NC_")
        ):
            continue
        protein = attributes.get("protein_id") or re.sub(
            r"^CDS:", "", attributes.get("ID", "")
        )
        if protein:
            segments[protein].append((int(field[3]), int(field[4]), field[6]))
            if match := members.GENE_ID.search(attributes.get("Dbxref", "")):
                gene_of[protein] = match.group()[7:]
    exons = {}
    for protein, parts in segments.items():
        parts.sort()
        if parts[0][2] == "-":
            parts.reverse()
        exons[protein] = [end - start + 1 for start, end, _ in parts]
    return exons, gene_of


def lookup(exons: dict[str, list[int]], protein: str) -> list[int] | None:
    """Return the CDS lengths of a protein ID with or without its version."""
    return exons.get(protein) or exons.get(VERSION.sub("", protein))


def introns(lengths: list[int]) -> list[float]:
    """Return the intron positions of a protein in residues."""
    positions, total = [], 0
    for length in lengths[:-1]:
        total += length
        positions.append(total / 3)
    return positions


def longest(ref: dict, exons: dict[str, list[int]], genes=None) -> dict[str, tuple]:
    """Return the longest protein with a CDS model of each gene.

    Each value is the sequence and the CDS lengths. genes limits the genes.
    """
    best = {}
    for gene, protein, sequence in members.proteins(ref):
        if genes is not None and gene not in genes:
            continue
        lengths = lookup(exons, protein)
        if lengths and len(sequence) > len(best.get(gene, ("", []))[0]):
            best[gene] = (sequence, lengths)
    return best


def human_parents(manifest: dict) -> dict[str, tuple]:
    """Return the MANE Select protein and CDS lengths of each human gene.

    The proteins are read directly. members.proteins keeps one ID for each
    sequence of a gene. That ID may not be the MANE Select one.
    """
    ref = manifest["references"][manifest["blast"]["human"]]
    exons, gene_of = cds_exons(ref, mane=True)
    best = {}
    for header, sequence in SimpleFastaParser(read_lines(ref["files"]["proteins"])):
        protein = header.split()[0] if header else ""
        if protein in exons and protein in gene_of:
            sequence = re.sub(r"[*+]", "", sequence)
            gene = gene_of[protein]
            if len(sequence) > len(best.get(gene, ("", []))[0]):
                best[gene] = (sequence, exons[protein])
    return best


def diamond(queries: dict[str, str], targets: dict[str, str]) -> list[list[str]]:
    """Return DIAMOND blastp rows of queries against targets.

    The columns are query, target, qstart, qend, sstart, send, bitscore,
    and the gapped query and target sequences.
    """
    program = str(Path(os.environ.get("DIAMOND_BIN", "")) / "diamond")
    threads = os.environ.get("THREADS", "4")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name, seqs in (("targets", targets), ("queries", queries)):
            (work / f"{name}.fa").write_text(
                "".join(f">{key}\n{seq}\n" for key, seq in seqs.items())
            )
        subprocess.run(
            [
                program,
                "makedb",
                "--quiet",
                "--in",
                work / "targets.fa",
                "--db",
                work / "db",
            ],
            check=True,
        )
        result = subprocess.run(
            [
                program,
                "blastp",
                "--quiet",
                "--very-sensitive",
                "--query",
                work / "queries.fa",
                "--db",
                work / "db",
                "--tmpdir",
                work,
                "--evalue",
                EVALUE,
                "--max-target-seqs",
                str(len(targets)),
                "--threads",
                threads,
                "--outfmt",
                "6",
                "qseqid",
                "sseqid",
                "qstart",
                "qend",
                "sstart",
                "send",
                "bitscore",
                "qseq_gapped",
                "sseq_gapped",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
    return [line.split("\t") for line in result.stdout.splitlines() if line]


def residue_map(qstart: int, sstart: int, qaln: str, saln: str) -> dict[int, int]:
    """Map the member's residue numbers to the human residue numbers."""
    mapping, q, s = {}, qstart, sstart
    for a, b in zip(qaln, saln, strict=True):
        if a != "-" and b != "-":
            mapping[q] = s
        if a != "-":
            q += 1
        if b != "-":
            s += 1
    return mapping


def classify(row: list[str], member: list[int], parent: tuple) -> list[str] | None:
    """Return the measures and call of one alignment. None means no call."""
    qstart, _, sstart, send = (int(value) for value in row[2:6])
    qaln, saln = row[7], row[8]
    pairs = [(a, b) for a, b in zip(qaln, saln, strict=True) if a != "-" and b != "-"]
    identity = sum(a == b for a, b in pairs) / max(len(pairs), 1)
    mapping = residue_map(qstart, sstart, qaln, saln)
    mapped = []
    for position in introns(member):
        center = round(position)
        near = [
            mapping[i]
            for i in range(center - SEARCH, center + SEARCH + 1)
            if i in mapping
        ]
        if near:
            mapped.append(near[len(near) // 2] + position - center)
    human = introns(parent[1])
    lost = kept = 0
    for y in human:
        if y < sstart + END or y > send - END:
            continue
        if any(abs(y - z) <= NEAR for z in mapped):
            kept += 1
        else:
            lost += 1
    novel = sum(1 for z in mapped if not any(abs(y - z) <= NEAR for y in human))
    aligned = send - sstart + 1
    coverage = aligned / len(parent[0])
    ok = (
        human
        and identity >= IDENTITY
        and coverage >= COVERAGE
        and (aligned >= ALIGNED or coverage >= FULL)
    )
    if ok and lost >= 2:
        call = "partial" if kept else "processed"
    elif ok and lost == 1 and not kept and not novel and coverage >= FULL:
        call = "processed"
    else:
        return None
    return [f"{identity:.3f}", f"{coverage:.3f}", aligned, lost, kept, novel, call]


def run(bundle: str, manifest: dict, parents: dict[str, tuple]) -> None:
    ref = manifest["references"][bundle]
    if ref.get("members") != "blast":
        log(f"{bundle} skipped. Its members are {ref.get('members')}, not blast.")
        return
    lists, family = {}, {}
    for category in ref["categories"]:
        if category == "mito":
            continue
        lists[category] = read_tsv(ROOT / "bundles" / bundle / f"{category}.tsv")
        for row in read_tsv(ROOT / "blast" / bundle / f"{category}.tsv"):
            family[row[0]] = (row[2], row[3])
    genes = {row[0] for rows in lists.values() for row in rows}
    best = longest(ref, cds_exons(ref)[0], genes)
    queries = {gene: best[gene][0] for gene in sorted(best)}
    targets = {
        human: parents[human][0]
        for human in sorted({family[g][0] for g in queries if g in family})
        if human in parents
    }
    hits = {}
    if queries and targets:
        for row in diamond(queries, targets):
            gene = row[0]
            if family.get(gene, ("",))[0] != row[1]:
                continue
            if gene not in hits or float(row[6]) > float(hits[gene][6]):
                hits[gene] = row
    for category, rows in lists.items():
        out = []
        for gene, name, biotype in rows:
            if gene not in hits:
                continue
            human, human_name = family[gene]
            call = classify(hits[gene], best[gene][1], parents[human])
            if call:
                out.append([gene, name, biotype, human, human_name, *call])
        write_tsv(OUT / bundle / f"{category}.tsv", HEADER, out)
        log(f"{bundle} {category}: {len(out)} of {len(rows)} called")


def main() -> None:
    args = parser(__doc__)
    args.add_argument("bundles", nargs="+", metavar="BUNDLE")
    args = args.parse_args()
    manifest = load_manifest()
    parents = human_parents(manifest)
    for bundle in args.bundles:
        run(bundle, manifest, parents)


if __name__ == "__main__":
    main()
