# SPDX-License-Identifier: GPL-3.0-or-later
"""Write the references/ files of a RefSeq assembly and its Ensembl twin.

ACCESSION is a RefSeq assembly such as GCF_000001405.40. It can also be
a RefSeq mitochondrial genome such as NC_012920.1.

The NCBI Datasets API gives the organism, aliases, and annotation
release. The assembly report gives the mito and plastid sequences.
md5checksums.txt gives the md5 of each file.

The Ensembl REST API then looks for a genome of the same taxon with the
same GenBank accession number. Ensembl and Ensembl Genomes both count.
The Ensembl CHECKSUMS files give the BSD sums.

A bundle ID is ASSEMBLY/SOURCE-RELEASE. ASSEMBLY is the GenBank
accession of the assembly. GCA_000001405.29/RefSeq-RS_2026_11 is an
example.

The RefSeq and Ensembl annotations of one assembly sit in one folder. A
RefSeq assembly without a GenBank pair keeps its own accession.

A mitochondrial genome gets a bundle of its own with only a mito list.
Its bundle ID is ACCESSION/RefSeq. NCBI E-utilities give its organism
and its annotation as GFF3. The genes keep the GeneIDs of the record.

An assembly may use another mitochondrial sequence. Its own mito list is
kept apart.

Hemoglobin goes to vertebrates. The members table of references.yaml
gives the member source of a taxon. Any other taxon gets blast and a
proteins file.

The sha256 and retrieved fields stay empty. download.py fills them.

RefSeq annotations of NCBI live in annotation_releases/. Annotations
that RefSeq takes from FlyBase, WormBase, SGD, or TAIR live in the
latest assembly directory. Their release label comes from the
annotation name.

An annotation from any other submitter gets the date NCBI released it.
Submitter names can hold any character. One holds a slash.

release_labels in references.yaml overrides the label for some names.
--release overrides both.

An existing file is kept unless --force is given. --dry-run prints the
entries instead of writing them.

Read each new entry before you build it. Notes on caveats are written by
hand.

examples:
  uv run scripts/add.py GCF_000001405.40
  uv run scripts/add.py --dry-run --no-ensembl GCF_000001735.4
  uv run scripts/add.py --release Araport11 GCF_000001735.4
  uv run scripts/add.py NC_012920.1
"""

import sys

from lib import common
from lib.add import new_entries, save


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "accessions",
        nargs="+",
        metavar="ACCESSION",
        help="A RefSeq assembly or mitochondrial genome.",
    )
    cli.add_argument(
        "--release",
        metavar="LABEL",
        help="The release label of the RefSeq bundle. It overrides the label "
        "from the annotation name.",
    )
    cli.add_argument(
        "--no-ensembl", action="store_true", help="Do not look for an Ensembl twin."
    )
    cli.add_argument(
        "--force", action="store_true", help="Overwrite existing reference files."
    )
    cli.add_argument(
        "--dry-run", action="store_true", help="Print the entries. Write nothing."
    )
    args = cli.parse_args()
    manifest = common.load_manifest()
    found = new_entries(manifest, args.accessions, args.release, not args.no_ensembl)
    if not args.dry_run:
        save(found, args.force)
        return
    handler = common.yaml()
    for bundle, ref in found:
        print(f"# {(common.REFERENCES / f'{bundle}.yaml').name}")
        handler.dump(ref, sys.stdout)


if __name__ == "__main__":
    main()
