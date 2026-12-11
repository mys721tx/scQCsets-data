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

import datetime
import hashlib
import http.client
import json
import os
import shutil
import sys
import time
import urllib.request
from pathlib import Path

from ruamel.yaml.scalarstring import DoubleQuotedScalarString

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


def drop_keys(path: Path, keys: list[str]) -> None:
    """Rewrite a JSON file without some of its top-level keys."""
    data = json.loads(path.read_bytes())
    for key in keys:
        data.pop(key, None)
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":")) + "\n"
    path.write_text(text, encoding="utf-8")


def fetch(url: str, path: Path, accept: str | None = None) -> None:
    """Download a URL to a path.

    urllib reads a connection that closes early as a complete file. The
    size is checked against the length the server announced. A short
    transfer resumes with an HTTP range request. A chunked answer that
    stops early raises an error. It is fetched again.
    """
    path.write_bytes(b"")
    total = None
    for attempt in range(1, ATTEMPTS + 1):
        have = path.stat().st_size
        headers = {"Range": f"bytes={have}-"} if have else {}
        if accept:
            headers["Accept"] = accept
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
        except (OSError, http.client.HTTPException):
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
    # Each entry comes with its bundle. A resource has the bundle None.
    entries = []
    if not args.bundles or args.resources:
        entries += [(None, entry) for entry in manifest["resources"].values()]
    every = [] if args.resources else list(manifest["references"])
    for bundle in args.bundles or every:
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
        fetch(entry["url"], part, entry.get("accept"))
        if keys := entry.get("drop"):
            drop_keys(part, list(keys))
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
