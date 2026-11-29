# /// script
# requires-python = ">=3.10"
# dependencies = ["ruamel.yaml>=0.18"]
# ///
"""Build the lists of references.yaml into bundles/.

The annotations come from raw/. Run download.py first. Each annotation
is read once for all of its categories. Each list is a TSV with the
columns gene_id, Name, and biotype.

A mito list holds every gene on the sequence the bundle names as mito.
The other lists take their members from a snapshot. The bundle names
the snapshot directory. It is hgnc/, mgi/, the directory of an
Alliance source, or blast/BUNDLE/. Run members.py to refresh them.

The other snapshots hold HGNC, MGI, RGD, ZFIN, Xenbase, FlyBase,
WormBase, or SGD IDs. RefSeq gives those IDs in Dbxref. A RefSeq gene
without one takes it from the other lines of its GeneID. Ensembl gives
them in description. Ensembl fly and worm genes carry the FlyBase or
WormBase ID as gene_id. Some Ensembl genes give an NCBI GeneID in
description instead. A bundle can name a RefSeq bundle of the same
assembly as xref_bridge. That annotation then maps the GeneID to the ID.
Only genes on chromosomes and their scaffolds count. Genes on alternate
loci and patches do not. A blast snapshot holds gene IDs of the bundle
itself.

The gene_id column takes Ensembl's gene_id or RefSeq's GeneID. Without
either it takes the GFF3 ID with any "source:" prefix removed. The
biotype column takes Ensembl's biotype or RefSeq's gene_biotype. A GTF
gene takes its gene_name and gene_biotype from any of its lines. Values
the source does not give stay empty.

examples:
  uv run scripts/build.py
  uv run scripts/build.py GCF_000001405.40__RefSeq-RS_2026_11
  uv run scripts/build.py --out /tmp/bundles
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import (
    ROOT,
    load_manifest,
    local_path,
    parser,
    read_lines,
    read_tsv,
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


def gff3_gene(attributes: str, id_fallback: bool) -> tuple[str, str, str]:
    """Return gene_id, Name, and biotype from GFF3 attributes."""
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
    return gene_id, name, biotype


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


def xref_pattern(path: Path) -> re.Pattern:
    """Return the ID pattern of a snapshot."""
    with open(path, encoding="utf-8") as handle:
        column = handle.readline().split("\t")[0]
    if column == "zfin_id":
        return re.compile(r"ZDB-GENE-[0-9]+-[0-9]+")
    if column == "fb_id":
        return re.compile(r"FBgn[0-9]+")
    if column == "wb_id":
        return re.compile(r"WBGene[0-9]+")
    if column == "rgd_id":
        return re.compile(r"(?<=RGD:)[0-9]+|(?<=RGD Symbol%3BAcc:)[0-9]+")
    if column == "xenbase_id":
        return re.compile(r"XB-GENE-[0-9]+")
    if column == "sgd_id":
        return re.compile(r"(?<=:)S[0-9]{9}")
    return re.compile(column.split("_")[0].upper() + r":[0-9]+")


def bridge_ids(ref: dict, pattern: re.Pattern) -> dict[str, str]:
    """Return the IDs a RefSeq annotation gives its GeneIDs."""
    ids: dict[str, str] = {}
    for line in read_lines(ref["files"]["annotation"]):
        if (gene_id := GENE_ID.search(line)) and (match := pattern.search(line)):
            ids.setdefault(gene_id.group(), match.group())
    return ids


def build(bundle: str, references: dict, out: Path) -> None:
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
            path = ROOT / members / f"{category}.tsv"
            pattern = xref_pattern(path)
            xref[category] = {row[0] for row in read_tsv(path)}
    primary = primary_seqids(local_path(files["assembly_report"])) if xref else set()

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
        if attributes.startswith('gene_id "'):
            gene_id = GTF_ID.search(attributes).group(1)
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


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="A bundle ID from references.yaml. Without one, every bundle is built.",
    )
    cli.add_argument(
        "--out",
        type=Path,
        default=ROOT / "bundles",
        metavar="DIR",
        help="The directory to write the bundles into. The default is bundles/.",
    )
    args = cli.parse_args()
    references = load_manifest()["references"]
    for bundle in args.bundles or references:
        build(bundle, references, args.out)


if __name__ == "__main__":
    main()
