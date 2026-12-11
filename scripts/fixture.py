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

from pathlib import Path

from lib import common
from lib.fixture import HEADER, bundle_rows, merge, part, write_part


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
