# SPDX-License-Identifier: GPL-3.0-or-later
"""Write a review report of the lists in bundles/.

The report flags the lists a person should read. Each flag has a code.

flags:
  mito_counts    The protein-coding, rRNA, or tRNA genes of a mito list
                 differ from the expected counts of the clade. The expected
                 counts are in references.yaml. The lineage comes from the
                 NCBI Datasets API.
  twin_mismatch  The RefSeq and Ensembl lists of one assembly differ in
                 size by more than 10% and 2 genes.
  empty          A list has no genes.
  inflated       A list has more than 1.5 times the genes of the human
                 reference list. A bundle with a blast_reference is held
                 to that reference's list. Retrocopies often cause this.
  pseudogenes    More than a quarter of a list is pseudogenes.
  unnamed        More than half of a list other than mito has no Name.

A reference can list the codes it has already been reviewed for under
accepted. The report shows those flags apart from the new ones.

The exit status is 1 when --strict is given and a new flag is found.

examples:
  uv run scripts/check.py
  uv run scripts/check.py --out report.md --strict
"""

import sys
from pathlib import Path

from lib import common
from lib.check import check, report


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "--out",
        type=Path,
        metavar="FILE",
        help="The file to write the report to. Without it the report is printed.",
    )
    cli.add_argument(
        "--strict", action="store_true", help="Exit with status 1 on new flags."
    )
    args = cli.parse_args()
    results = check(common.load_manifest())
    text = report(results)
    if args.out:
        args.out.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    if args.strict and any(new for _, _, new, _ in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
