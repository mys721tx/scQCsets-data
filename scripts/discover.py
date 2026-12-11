# SPDX-License-Identifier: GPL-3.0-or-later
"""Find the RefSeq and Ensembl annotations that references/ lacks.

The NCBI Datasets API lists every current RefSeq annotation of each
taxon under track in references.yaml. The Ensembl REST API gives the
twin of each.

A missing bundle ID means a new genome, a new RefSeq annotation release,
or a new Ensembl release.

NCBI E-utilities give the RefSeq mitochondrial genomes of each taxon.
Each gets a bundle of its own.

The output has one RefSeq accession for each line. add.py takes it.

--json writes the accessions and the missing bundle IDs as JSON instead.

examples:
  uv run scripts/discover.py
  uv run scripts/discover.py | xargs uv run scripts/add.py
"""

import json
import sys

from lib import common
from lib.discover import missing


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("--json", action="store_true", help="Write JSON.")
    args = cli.parse_args()
    found = missing(common.load_manifest())
    if args.json:
        print(json.dumps([{"accession": a, "bundles": b} for a, b in found]))
    else:
        for accession, _ in found:
            print(accession)
    for accession, bundles in found:
        print(f"{accession}: {', '.join(bundles)}", file=sys.stderr)


if __name__ == "__main__":
    main()
