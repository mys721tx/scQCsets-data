# SPDX-License-Identifier: GPL-3.0-or-later
"""Download the files of the manifest into raw/ and check them.

A file in raw/ is kept when its sha256 matches the manifest. Any other
file is downloaded.

lib/net.py fetches each file. A transfer that stops early resumes where it
stopped. Each file gets up to ten attempts. The wait between attempts
doubles from 2 seconds up to 5 minutes. A server that refuses or cuts
connections for a while is then waited out.

A download must match the sha256 in the manifest. A mismatched download
is deleted.

An entry without a sha256 is new. Its sha256, md5, and retrieved date
are written into the manifest. Check a new entry against the checksums
its source publishes before you commit it.

The exit status is 1 when any download fails its check.

--file takes only the named files of each bundle such as annotation.

An entry can name the accept header of its request. An API then
answers in that format. An entry can also drop top-level keys of a JSON
answer. A key such as a query time changes with each call. The file is
saved without those keys before it is checked.

--resources fetches the resources. Without bundles it fetches only
them. members.py reads them.

examples:
  uv run scripts/download.py
  uv run scripts/download.py GCA_000001405.29/RefSeq-RS_2026_11
  uv run scripts/download.py --resources
  uv run scripts/download.py --file annotation GCA_000001405.29/Ensembl-116
"""

import sys

from lib.common import load_manifest, parser
from lib.download import download, entries


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="A bundle ID from references/. Without one, every file is "
        "fetched. That includes the resources.",
    )
    cli.add_argument(
        "--resources",
        action="store_true",
        help="Fetch the resources. Without bundles, fetch only them.",
    )
    cli.add_argument(
        "--file",
        action="append",
        metavar="KEY",
        help="Fetch only this file of each bundle such as annotation. "
        "Give it once for each file.",
    )
    args = cli.parse_args()
    manifest = load_manifest()
    found = entries(manifest, args.bundles, args.resources, args.file)
    sys.exit(1 if download(manifest, found) else 0)


if __name__ == "__main__":
    main()
