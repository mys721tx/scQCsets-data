# SPDX-License-Identifier: GPL-3.0-or-later
"""Fetch the files of the manifest into raw/ and check their sha256.

scripts/download.py describes the checks, new entries, and the accept
and drop keys of an entry.
"""

import datetime
import hashlib
import json
import os
import sys
from pathlib import Path

from ruamel.yaml.scalarstring import DoubleQuotedScalarString

from .common import RAW, local_path, save_manifest
from .net import fetch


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


def entries(
    manifest: dict,
    bundles: list[str] | None = None,
    resources: bool = False,
    keys: list[str] | None = None,
) -> list[tuple[str | None, dict]]:
    """Return the file entries to fetch with their bundles.

    A resource has the bundle None. Without bundles every file is taken.
    That includes the resources. resources adds the resources. Without
    bundles it takes only them. keys takes only the named files of each
    bundle such as annotation.
    """
    found = []
    if not bundles or resources:
        found += [(None, entry) for entry in manifest["resources"].values()]
    every = [] if resources else list(manifest["references"])
    for bundle in bundles or every:
        files = manifest["references"][bundle]["files"]
        found += [(bundle, files[key]) for key in keys or files if key in files]
    return found


def fetch_entry(entry: dict) -> str:
    """Make the raw/ file of an entry match the manifest. Return the outcome.

    ok means the file was there and matched. fetched means it was
    downloaded and matched. new means the entry had no sha256. Its
    sha256, md5, and retrieved date are then written into the entry.
    mismatch means the download did not match. It is deleted.
    """
    path = local_path(entry)
    want = entry.get("sha256")
    if path.exists() and want and digest(path, "sha256") == want:
        return "ok"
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
        return "new"
    if got == want:
        part.replace(path)
        return "fetched"
    part.unlink()
    return "mismatch"


def download(manifest: dict, found: list[tuple[str | None, dict]]) -> int:
    """Fetch file entries and save the new ones. Return the mismatches.

    Each file prints a line as it ends. A mismatch goes to stderr.
    """
    RAW.mkdir(exist_ok=True)
    changed: set[str | None] = set()
    mismatches = 0
    for bundle, entry in found:
        outcome = fetch_entry(entry)
        path = local_path(entry)
        if outcome == "mismatch":
            print(f"MISMATCH  {path}", file=sys.stderr)
            mismatches += 1
            continue
        print(f"{outcome:<10}{path}")
        if outcome == "new":
            changed.add(bundle)
    if changed:
        # Only the changed files are written. Parallel runs on other
        # bundles then keep their own changes.
        bundles = sorted(bundle for bundle in changed if bundle)
        save_manifest(manifest, bundles, top=None in changed)
    return mismatches
