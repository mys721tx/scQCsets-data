# SPDX-License-Identifier: GPL-3.0-or-later
"""Shared helpers for the scripts that read the manifest.

The manifest is references.yaml and the files of references/.
"""

import argparse
import gzip
import os
import sys
import time
import urllib.parse
import urllib.request
import zipfile
from collections.abc import Iterable, Iterator, MutableMapping
from pathlib import Path

from ruamel.yaml import YAML

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "references.yaml"
REFERENCES = ROOT / "references"
RAW = ROOT / "raw"

# Bytes that are not UTF-8 pass through unchanged.
ERRORS = "surrogateescape"

START = time.monotonic()


def clock(seconds: float) -> str:
    """Format seconds as hours, minutes, and seconds like 1h02m03s."""
    seconds = int(seconds)
    hours, rest = divmod(seconds, 3600)
    minutes, seconds = divmod(rest, 60)
    return (
        f"{hours}h{minutes:02d}m{seconds:02d}s"
        if hours
        else f"{minutes}m{seconds:02d}s"
    )


def log(message: str) -> None:
    """Print a progress line to stderr after the time since the start."""
    print(
        f"[{clock(time.monotonic() - START):>9}] {message}", file=sys.stderr, flush=True
    )


def parser(doc: str) -> argparse.ArgumentParser:
    """Return an argument parser whose help is a module docstring.

    The first line of the docstring is the description. The rest is shown
    after the options. Its line breaks are kept.
    """
    summary, _, details = doc.strip().partition("\n")
    return argparse.ArgumentParser(
        description=summary,
        epilog=details.strip() or None,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )


def represent_null(dumper, _):
    """Write null as null. ruamel.yaml would leave the value empty."""
    return dumper.represent_scalar("tag:yaml.org,2002:null", "null")


def yaml() -> YAML:
    """Return a YAML reader and writer that keeps comments and layout."""
    handler = YAML()
    handler.preserve_quotes = True
    handler.width = 4096
    handler.indent(mapping=2, sequence=4, offset=2)
    handler.representer.add_representer(type(None), represent_null)
    return handler


class References(MutableMapping):
    """The files of references/. Each is read when its bundle is first used.

    Each file holds one reference. Its path below references/ is the bundle
    ID. GCA_000001405.29/RefSeq-RS_2026_11.yaml is one. Listing the bundles
    reads no file. A script that needs a few bundles then reads
    only those. The size of references/ costs it nothing.
    """

    def __init__(self, directory: Path) -> None:
        self.directory = directory
        paths = sorted(directory.glob("*/*.yaml"))
        self.bundles = dict.fromkeys(
            path.relative_to(directory).with_suffix("").as_posix() for path in paths
        )
        self.loaded: dict[str, dict] = {}

    def __getitem__(self, bundle: str) -> dict:
        if bundle not in self.loaded:
            if bundle not in self.bundles:
                raise KeyError(bundle)
            self.loaded[bundle] = yaml().load(self.directory / f"{bundle}.yaml")
        return self.loaded[bundle]

    def __setitem__(self, bundle: str, ref: dict) -> None:
        self.bundles[bundle] = None
        self.loaded[bundle] = ref

    def __delitem__(self, bundle: str) -> None:
        del self.bundles[bundle]
        self.loaded.pop(bundle, None)

    def __iter__(self) -> Iterator[str]:
        return iter(list(self.bundles))

    def __len__(self) -> int:
        return len(self.bundles)

    def __contains__(self, bundle: object) -> bool:
        return bundle in self.bundles


def load_manifest() -> dict:
    """Return references.yaml with the files of references/ under references.

    The files are read only when used. See References.
    """
    manifest = yaml().load(MANIFEST)
    manifest["references"] = References(REFERENCES)
    return manifest


def save_manifest(
    manifest: dict, bundles: Iterable[str] | None = None, top: bool = True
) -> None:
    """Write a manifest back to references.yaml and references/.

    bundles limits the files of references/ that are written. Without it,
    every reference that was read is written. top=False leaves
    references.yaml alone. Runs in parallel then write only the files they
    changed.
    """
    handler = yaml()
    references = manifest["references"]
    if top:
        del manifest["references"]
        try:
            handler.dump(manifest, MANIFEST)
        finally:
            manifest["references"] = references
    if bundles is None:
        bundles = getattr(references, "loaded", references)
    for bundle in bundles:
        path = REFERENCES / f"{bundle}.yaml"
        path.parent.mkdir(parents=True, exist_ok=True)
        handler.dump(references[bundle], path)


def blast_reference(taxa: Iterable[int], manifest: dict) -> str | None:
    """Return the curated bundle for a blast bundle of a lineage.

    taxa is the lineage from the root to the taxon. The deepest clade of
    the references table of blast wins. None means human.
    """
    depth = {taxid: number for number, taxid in enumerate(taxa)}
    found = [
        (depth[entry["clade"]], entry["bundle"])
        for entry in manifest["blast"].get("references") or []
        if entry["clade"] in depth
    ]
    return max(found)[1] if found else None


def ncbi_key() -> str:
    """Return the NCBI API key or an empty string.

    NCBI_API_KEY in the environment comes first. Otherwise the key is read
    from a line NCBI_API_KEY=KEY in .env at the top of the repository.
    .env is ignored by git. A key raises the NCBI limit from 3 to 10
    requests a second.
    """
    if key := os.environ.get("NCBI_API_KEY"):
        return key
    path = ROOT / ".env"
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            name, _, value = line.strip().partition("=")
            if name.strip() == "NCBI_API_KEY":
                return value.strip().strip("\"'")
    return ""


def request(url: str, headers: dict[str, str] | None = None) -> urllib.request.Request:
    """Return a request for a URL that carries the NCBI API key to NCBI APIs.

    The Datasets API takes the key in an api-key header. E-utilities takes
    it as the api_key parameter. The key is added to the request only.
    Callers that print the URL then do not print the key.
    """
    headers = dict(headers or {})
    key = ncbi_key()
    host = urllib.parse.urlsplit(url).hostname or ""
    if key and host == "api.ncbi.nlm.nih.gov":
        headers["api-key"] = key
    elif key and host == "eutils.ncbi.nlm.nih.gov":
        url += ("&" if "?" in url else "?") + urllib.parse.urlencode({"api_key": key})
    return urllib.request.Request(url, headers=headers)


def local_path(entry: dict) -> Path:
    """Return the local path in raw/ of a file entry."""
    return RAW / (entry.get("file") or entry["url"].rsplit("/", 1)[-1])


def read_lines(entry: dict) -> Iterator[str]:
    """Yield the decompressed lines of a file entry.

    A .gz file is gunzipped. A .zip file is unzipped. The entry's member
    names the zip entry to read. Without it every entry is read.
    """
    path = local_path(entry)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors=ERRORS) as handle:
            yield from handle
    elif path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            names = [entry["member"]] if "member" in entry else archive.namelist()
            for name in names:
                with archive.open(name) as handle:
                    for line in handle:
                        yield line.decode("utf-8", errors=ERRORS)
    else:
        with open(path, encoding="utf-8", errors=ERRORS) as handle:
            yield from handle


def read_tsv(path: Path) -> list[list[str]]:
    """Return the rows of a TSV file without its header."""
    with open(path, encoding="utf-8", errors=ERRORS) as handle:
        handle.readline()
        return [line.rstrip("\n").split("\t") for line in handle]


# The columns of a ground truth snapshot. Each row pairs a gene of the
# source with a human member. A source leaves the columns it lacks empty.
TRUTH_HEADER = (
    "gene_id",
    "hgnc_id",
    "evidence",
    "symbol",
    "locus_type",
    "algorithms_match",
    "out_of_algorithms",
    "is_best_score",
    "is_best_rev_score",
    "complex",
    "family",
    "tables",
)


def truth_path(source: str, category: str) -> Path:
    """Return the ground truth snapshot of one source and category."""
    return ROOT / "ground_truth" / source / f"{category}.tsv"


def truth_row(gene_id: str, hgnc_id: str, evidence: str, **fields: str) -> tuple:
    """Return a ground truth row with the named columns filled."""
    unknown = set(fields) - set(TRUTH_HEADER[3:])
    if unknown:
        raise ValueError(f"no truth column {sorted(unknown)[0]}")
    return (gene_id, hgnc_id, evidence) + tuple(
        fields.get(column, "") for column in TRUTH_HEADER[3:]
    )


def write_tsv(path: Path, header: Iterable[str], rows: Iterable[Iterable]) -> int:
    """Write a TSV file and return its number of rows."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(str(value) for value in row) + "\n" for row in rows]
    path.write_text(
        "\t".join(header) + "\n" + "".join(lines), encoding="utf-8", errors=ERRORS
    )
    return len(lines)
