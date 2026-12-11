# SPDX-License-Identifier: GPL-3.0-or-later
"""Build the lists of references/ into bundles/.

The annotations come from raw/. Run download.py first. Each annotation
is read once for all of its categories.

Each list is a TSV with the columns gene_id, Name, and biotype.

A mito list holds every gene on the sequence the bundle names as mito.

The other lists take their members from a snapshot. The bundle names
the source of the snapshot. A curated source keeps its ground truth in
ground_truth/SOURCE/. It is hgnc, mgi, an Alliance source, or
arabidopsis. A blast source keeps its snapshots in blast/BUNDLE/. Run
members.py to refresh them.

A blast snapshot holds gene IDs of the bundle itself. The other
snapshots hold IDs of their source. The members table of
references.yaml gives the pattern of each source's IDs.

RefSeq gives those IDs in Dbxref. A RefSeq gene without one takes it
from the other lines of its GeneID.

Ensembl gives them in description. Ensembl fly and worm genes carry the
FlyBase or WormBase ID as gene_id.

Some Ensembl genes give an NCBI GeneID in description instead. A bundle
can name a RefSeq bundle of the same assembly as xref_bridge. That
annotation then maps the GeneID to the ID. Only its genes on chromosomes
and their scaffolds count. Genes on alternate loci and patches do not.
The mito and plastid sequences of the bundle count even when the
assembly report leaves them out.

The gene_id column takes Ensembl's gene_id or RefSeq's GeneID. Without
either it takes the GFF3 ID with any "source:" prefix removed.

The biotype column takes Ensembl's biotype or RefSeq's gene_biotype. A
GTF gene takes its gene_name and gene_biotype from any of its lines.
Values the source does not give stay empty.

The GHOST KH models of 2008 and 2010 come in an older GFF2 format. It
has no gene lines. Each mRNA line names its transcript in a Target
attribute such as KH.C2.208.v2.A.SL4-1. The gene is the part before
".v". Here that is KH.C2.208. GHOST names its protein headers the same way.

examples:
  uv run scripts/build.py
  uv run scripts/build.py GCA_000001405.29/RefSeq-RS_2026_11
  uv run scripts/build.py --out /tmp/bundles
"""

from pathlib import Path

from lib.build import build
from lib.common import ROOT, load_manifest, parser


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="A bundle ID from references/. Without one, every bundle is built.",
    )
    cli.add_argument(
        "--out",
        type=Path,
        default=ROOT / "bundles",
        metavar="DIR",
        help="The directory to write the bundles into. The default is bundles/.",
    )
    args = cli.parse_args()
    manifest = load_manifest()
    for bundle in args.bundles or manifest["references"]:
        build(bundle, manifest, args.out)


if __name__ == "__main__":
    main()
