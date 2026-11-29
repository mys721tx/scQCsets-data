# /// script
# requires-python = ">=3.10"
# dependencies = ["ruamel.yaml>=0.18"]
# ///
"""Download the files of references.yaml into raw/ and check them.

A file in raw/ is kept when its sha256 matches the manifest. Any other
file is downloaded. Each download gets three attempts. A download must
match the sha256 in the manifest. A mismatched download is deleted.

An entry without a sha256 is new. Its sha256, md5, and retrieved date
are written into the manifest. Check a new entry against the checksums
its source publishes before you commit it.

The exit status is 1 when any download fails its check.

examples:
  uv run scripts/download.py
  uv run scripts/download.py GCF_000001405.40__RefSeq-RS_2026_11
"""

import datetime
import hashlib
import shutil
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import RAW, load_manifest, local_path, parser, save_manifest

ATTEMPTS = 3


def digest(path: Path, algorithm: str) -> str:
    value = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        while block := handle.read(1 << 20):
            value.update(block)
    return value.hexdigest()


def fetch(url: str, path: Path) -> None:
    """Download a URL to a path. Failed attempts are retried."""
    for attempt in range(1, ATTEMPTS + 1):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                with open(path, "wb") as handle:
                    shutil.copyfileobj(response, handle)
            return
        except OSError:
            if attempt == ATTEMPTS:
                raise
            time.sleep(2 * attempt)


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="A bundle ID from references.yaml. Without one, every file is "
        "fetched. That includes the resources.",
    )
    args = cli.parse_args()
    manifest = load_manifest()
    entries = []
    if not args.bundles:
        entries += manifest["resources"].values()
    for bundle in args.bundles or manifest["references"]:
        entries += manifest["references"][bundle]["files"].values()

    RAW.mkdir(exist_ok=True)
    changed = failed = False
    for entry in entries:
        path = local_path(entry)
        want = entry.get("sha256")
        if path.exists() and want and digest(path, "sha256") == want:
            print(f"ok        {path}")
            continue
        part = path.with_name(path.name + ".part")
        fetch(entry["url"], part)
        got = digest(part, "sha256")
        if not want:
            part.replace(path)
            entry["sha256"] = got
            entry["md5"] = digest(path, "md5")
            entry["retrieved"] = datetime.date.today().isoformat()
            changed = True
            print(f"new       {path}")
        elif got == want:
            part.replace(path)
            print(f"fetched   {path}")
        else:
            part.unlink()
            print(f"MISMATCH  {path}", file=sys.stderr)
            failed = True
    if changed:
        save_manifest(manifest)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
