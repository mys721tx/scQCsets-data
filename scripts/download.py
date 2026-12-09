# SPDX-License-Identifier: GPL-3.0-or-later
"""Download the files of the manifest into raw/ and check them.

A file in raw/ is kept when its sha256 matches the manifest. Any other
file is downloaded.

A transfer can stop before the length the server announced. It then
resumes where it stopped. Each file gets up to ten attempts.

The wait between attempts doubles from 2 seconds up to 5 minutes. A
server that refuses or cuts connections for a while is then waited out.

A download must match the sha256 in the manifest. A mismatched download
is deleted.

An entry without a sha256 is new. Its sha256, md5, and retrieved date
are written into the manifest. Check a new entry against the checksums
its source publishes before you commit it.

The exit status is 1 when any download fails its check.

--file takes only the named files of each bundle, such as annotation.

examples:
  uv run scripts/download.py
  uv run scripts/download.py GCA_000001405.29/RefSeq-RS_2026_11
  uv run scripts/download.py --file annotation GCA_000001405.29/Ensembl-116
"""

import datetime
import hashlib
import os
import shutil
import sys
import time
import urllib.request
from pathlib import Path

from ruamel.yaml.scalarstring import DoubleQuotedScalarString

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import RAW, load_manifest, local_path, parser, save_manifest

ATTEMPTS = 10
LONGEST_WAIT = 300


def wait(attempt: int) -> int:
    """Return the seconds to wait after an attempt."""
    return min(2**attempt, LONGEST_WAIT)


def digest(path: Path, algorithm: str) -> str:
    value = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        while block := handle.read(1 << 20):
            value.update(block)
    return value.hexdigest()


def fetch(url: str, path: Path) -> None:
    """Download a URL to a path.

    urllib reads a connection that closes early as a complete file. The
    size is checked against the length the server announced. A short
    transfer resumes with an HTTP range request.
    """
    path.write_bytes(b"")
    total = None
    for attempt in range(1, ATTEMPTS + 1):
        have = path.stat().st_size
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=120) as response:
                if response.status == 206:
                    mode = "ab"
                    total = int(response.headers["Content-Range"].rsplit("/", 1)[1])
                else:
                    mode = "wb"
                    length = response.headers.get("Content-Length")
                    total = int(length) if length else None
                with open(path, mode) as handle:
                    shutil.copyfileobj(response, handle)
        except OSError:
            if attempt == ATTEMPTS:
                raise
            time.sleep(wait(attempt))
            continue
        if total is None or path.stat().st_size == total:
            return
        time.sleep(wait(attempt))
    raise OSError(f"{url} stopped at {path.stat().st_size} of {total} bytes")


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
        help="Also fetch the resources when bundles are given.",
    )
    cli.add_argument(
        "--file",
        action="append",
        metavar="KEY",
        help="Fetch only this file of each bundle, such as annotation. "
        "Give it once for each file.",
    )
    args = cli.parse_args()
    manifest = load_manifest()
    # Each entry comes with its bundle. A resource has the bundle None.
    entries = []
    if not args.bundles or args.resources:
        entries += [(None, entry) for entry in manifest["resources"].values()]
    for bundle in args.bundles or manifest["references"]:
        files = manifest["references"][bundle]["files"]
        keys = args.file or list(files)
        entries += [(bundle, files[key]) for key in keys if key in files]

    RAW.mkdir(exist_ok=True)
    changed: set[str | None] = set()
    failed = False
    for bundle, entry in entries:
        path = local_path(entry)
        want = entry.get("sha256")
        if path.exists() and want and digest(path, "sha256") == want:
            print(f"ok        {path}")
            continue
        # Each process gets its own partial file. Parallel runs then cannot
        # write into the same one.
        part = path.with_name(f"{path.name}.{os.getpid()}.part")
        fetch(entry["url"], part)
        got = digest(part, "sha256")
        if not want:
            part.replace(path)
            entry["sha256"] = got
            entry["md5"] = digest(path, "md5")
            today = datetime.date.today().isoformat()
            entry["retrieved"] = DoubleQuotedScalarString(today)
            changed.add(bundle)
            print(f"new       {path}")
        elif got == want:
            part.replace(path)
            print(f"fetched   {path}")
        else:
            part.unlink()
            print(f"MISMATCH  {path}", file=sys.stderr)
            failed = True
    if changed:
        # Only the changed files are written. Parallel runs on other
        # bundles then keep their own changes.
        bundles = sorted(bundle for bundle in changed if bundle)
        save_manifest(manifest, bundles, top=None in changed)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
