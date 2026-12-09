# SPDX-License-Identifier: GPL-3.0-or-later
"""Write the good and bad genes of every bundle to fixture/genomes.tsv.

scqcsets tests annotate() with this fixture. It copies the fixture of
the release it pins.

Good genes are list members. Each category gives two named
protein-coding genes. It also gives one named gene, one unnamed gene,
one pseudogene, and one gene of another biotype where it has them.

Bad genes come from the same annotation but are in no list. Up to three
look like QC genes, such as names that start with MT-, RPL, RPS, MRP, or
HB. Up to three are ordinary named protein-coding genes. One has no
name.

No bad gene shares a Name with a list member.

The picks are stable. Each comes from a hash of the bundle and gene ID.

The annotations come from raw/. Run download.py and build.py first.

The columns are bundle, gene_id, Name, biotype, and categories. The
categories of a good gene are its lists. A bad gene has none.

Without arguments every bundle is read again. That needs the annotation
of every bundle in raw/.

Bundle IDs write the rows of those bundles alone. Each goes to
raw/fixture/BUNDLE.tsv. batch.py writes them this way while the
annotation is still in raw/.

--merge puts those rows into the fixture. A bundle's new rows take the
place of its old ones. Bundles that references/ lacks are dropped. The
merged files are deleted.

examples:
  uv run scripts/fixture.py
  uv run scripts/fixture.py GCA_000001405.29/RefSeq-RS_2026_11
  uv run scripts/fixture.py --merge
"""

import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common  # noqa: E402
from build import (  # noqa: E402
    GENE_TYPES,
    GTF_BIOTYPE,
    GTF_ID,
    GTF_NAME,
    gff3_gene,
    target_gene,
)

PARTS = common.RAW / "fixture"
LOOKALIKE = re.compile(r"^(mt[-:]|rp[ls]|mrp[ls]|hb[a-z])", re.IGNORECASE)
HEADER = ("bundle", "gene_id", "Name", "biotype", "categories")


def rank(bundle: str, gene_id: str) -> str:
    return hashlib.sha1(f"{bundle}:{gene_id}".encode()).hexdigest()


def pick(rows: list, count: int, bundle: str) -> list:
    return sorted(rows, key=lambda row: rank(bundle, row[0]))[:count]


def annotation_genes(ref: dict) -> dict[str, list[str]]:
    """Return gene_id, Name, and biotype of every gene of an annotation."""
    genes: dict[str, list[str]] = {}
    for line in common.read_lines(ref["files"]["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9:
            continue
        attributes = field[8]
        if gene_id := target_gene(field[2], attributes):
            genes.setdefault(gene_id, [gene_id, "", ""])
        elif attributes.startswith('gene_id "'):
            gene_id = GTF_ID.search(attributes).group(1)
            gene = genes.setdefault(gene_id, [gene_id, "", ""])
            if not gene[1] and (match := GTF_NAME.search(attributes)):
                gene[1] = match.group(1)
            if not gene[2] and (match := GTF_BIOTYPE.search(attributes)):
                gene[2] = match.group(1)
        elif field[2] in GENE_TYPES:
            gene_id, name, biotype = gff3_gene(attributes, True)
            if gene_id:
                genes.setdefault(gene_id, [gene_id, name, biotype])
    return genes


def bundle_rows(bundle: str, ref: dict) -> list[tuple]:
    lists = {
        category: common.read_tsv(common.ROOT / "bundles" / bundle / f"{category}.tsv")
        for category in ref["categories"]
    }
    member_of = defaultdict(set)
    for category, rows in lists.items():
        for row in rows:
            member_of[row[0]].add(category)
    names = {row[1] for rows in lists.values() for row in rows if row[1]}

    good = {}
    for rows in lists.values():
        groups = (
            ([r for r in rows if r[1] and r[2] == "protein_coding"], 2),
            ([r for r in rows if r[1]], 1),
            ([r for r in rows if not r[1]], 1),
            ([r for r in rows if "pseudogene" in r[2]], 1),
            (
                [
                    r
                    for r in rows
                    if r[2] != "protein_coding" and "pseudogene" not in r[2]
                ],
                1,
            ),
        )
        for group, count in groups:
            for row in pick(group, count, bundle):
                good[row[0]] = row

    outside = [
        gene
        for gene_id, gene in annotation_genes(ref).items()
        if gene_id not in member_of
    ]
    groups = (
        (
            [
                g
                for g in outside
                if g[1] and LOOKALIKE.match(g[1]) and g[1] not in names
            ],
            3,
        ),
        (
            [
                g
                for g in outside
                if g[1] and g[2] == "protein_coding" and g[1] not in names
            ],
            3,
        ),
        ([g for g in outside if not g[1]], 1),
    )
    bad = {}
    for group, count in groups:
        for gene in pick(group, count, bundle):
            bad[gene[0]] = gene

    rows = [
        (bundle, *good[gene_id], ",".join(sorted(member_of[gene_id])))
        for gene_id in sorted(good)
    ]
    rows += [(bundle, *bad[gene_id], "") for gene_id in sorted(bad)]
    return rows


def part(bundle: str) -> Path:
    """Return the file that holds the new rows of one bundle."""
    return PARTS / f"{bundle}.tsv"


def write_part(bundle: str, ref: dict) -> int:
    """Write the rows of one bundle to its part. Return the number of rows.

    The rows go to a temporary file first. A merge that runs meanwhile
    then sees the whole part or none of it.
    """
    path = part(bundle)
    temporary = path.with_name(path.name + ".tmp")
    count = common.write_tsv(temporary, HEADER, bundle_rows(bundle, ref))
    temporary.replace(path)
    return count


def merge(out: Path) -> int:
    """Merge the parts into a fixture. Return the number of rows.

    A part takes the place of the old rows of its bundle. The rows follow
    the order of references/. A bundle that references/ lacks is dropped.
    The merged parts are deleted.
    """
    rows: dict[str, list] = defaultdict(list)
    if out.exists():
        for row in common.read_tsv(out):
            rows[row[0]].append(row)
    parts = sorted(PARTS.glob("**/*.tsv"))
    for path in parts:
        bundle = path.relative_to(PARTS).with_suffix("").as_posix()
        rows[bundle] = common.read_tsv(path)
    references = common.load_manifest()["references"]
    merged = [row for bundle in references for row in rows.get(bundle, [])]
    count = common.write_tsv(out, HEADER, merged)
    for path in parts:
        path.unlink()
    return count


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="Write the rows of these bundles to raw/fixture/.",
    )
    cli.add_argument(
        "--merge",
        action="store_true",
        help="Merge the rows in raw/fixture/ into the fixture.",
    )
    cli.add_argument(
        "--out",
        type=Path,
        default=common.ROOT / "fixture" / "genomes.tsv",
        metavar="FILE",
        help="The file to write. The default is fixture/genomes.tsv.",
    )
    args = cli.parse_args()
    references = common.load_manifest()["references"]
    if args.bundles:
        for bundle in args.bundles:
            count = write_part(bundle, references[bundle])
            print(f"{part(bundle)}: {count} genes")
    elif args.merge:
        print(f"{args.out}: {merge(args.out)} genes")
    else:
        rows = []
        for bundle, ref in references.items():
            rows += bundle_rows(bundle, ref)
        print(f"{args.out}: {common.write_tsv(args.out, HEADER, rows)} genes")


if __name__ == "__main__":
    main()
