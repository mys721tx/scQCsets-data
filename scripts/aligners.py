# SPDX-License-Identifier: GPL-3.0-or-later
# /// script
# requires-python = ">=3.10"
# dependencies = ["ruamel.yaml>=0.18"]
# ///
"""Time the blast step of members.py with BLAST, DIAMOND, and MMseqs2.

Each aligner runs the whole search of members.py blast on the given
bundles. That covers the reciprocal search, the paralog search, and the
plastid filter. The first aligner is the baseline. Each other aligner's
kept genes are compared with the baseline's for each category.

An aligner is blast, diamond:MODE, or mmseqs:SENSITIVITY. MODE is a
DIAMOND sensitivity such as default, sensitive, very-sensitive, or
ultra-sensitive. SENSITIVITY is the -s value of MMseqs2. It runs from 1
to 7.5.

Every aligner asks for an e-value of at most 1e-5 and 50 hits a query.
The bundles must be downloaded first. Their human lists in bundles/ must
be built. Nothing in blast/ is written.

The output is a TSV with one row for each aligner, bundle, and category.
The seconds column holds the time of the target database and all the
searches of the bundle. It repeats on each category row of the bundle.
The human and outgroup databases are timed once. Their row has the
category "shared databases". Progress goes to stderr.

environment:
  BLAST_BIN    The BLAST+ directory. Set it when blastp is not on the PATH.
  DIAMOND_BIN  The directory of diamond, when it is not on the PATH.
  MMSEQS_BIN   The directory of mmseqs, when it is not on the PATH.
  THREADS      The number of threads of each aligner. The default is 4.

examples:
  uv run scripts/aligners.py GCF_000002945.2__RefSeq-RS_2026_11
  THREADS=64 uv run scripts/aligners.py --out aligners.tsv \\
      --aligners blast diamond:very-sensitive mmseqs:7.5 BUNDLE...
"""

import os
import subprocess
import sys
import tempfile
import time
from collections import Counter
from collections.abc import Iterator
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import members  # noqa: E402
from common import load_manifest, parser, read_tsv, write_tsv  # noqa: E402

DEFAULT = [
    "blast",
    "diamond:very-sensitive",
    "diamond:ultra-sensitive",
    "mmseqs:5.7",
    "mmseqs:7.5",
]

HEADER = [
    "aligner",
    "bundle",
    "category",
    "seconds",
    "kept",
    "same",
    "missed",
    "extra",
]

START = time.monotonic()


def log(message: str) -> None:
    """Print a progress line to stderr after the time since the start."""
    elapsed = int(time.monotonic() - START)
    print(
        f"[{elapsed // 60:3d}m{elapsed % 60:02d}s] {message}",
        file=sys.stderr,
        flush=True,
    )


def table(stdout: str) -> Iterator[list[str]]:
    for line in stdout.splitlines():
        if line:
            yield line.split("\t")


class Diamond(members.Blast):
    """Run DIAMOND blastp with the interface of members.Blast."""

    def __init__(self, work: Path, mode: str) -> None:
        super().__init__(work)
        self.bin = os.environ.get("DIAMOND_BIN", "")
        self.mode = mode

    def database(self, name: str, proteins: dict[str, str]) -> Path:
        path = self.work / name
        subprocess.run(
            [self.program("diamond"), "makedb", "--quiet"]
            + ["--in", self.fasta(name, proteins), "--db", path],
            check=True,
        )
        return path

    def search(self, query: Path, database: Path) -> Iterator[list[str]]:
        result = subprocess.run(
            [self.program("diamond"), "blastp", "--quiet"]
            + ([] if self.mode == "default" else [f"--{self.mode}"])
            + ["--query", query, "--db", database, "--tmpdir", self.work]
            + ["--evalue", members.EVALUE, "--max-target-seqs", "50"]
            + ["--threads", self.threads, "--outfmt"]
            + members.BLAST_FIELDS.split(),
            check=True,
            capture_output=True,
            text=True,
        )
        yield from table(result.stdout)


class MMseqs(members.Blast):
    """Run MMseqs2 easy-search with the interface of members.Blast."""

    FIELDS = "query,target,pident,alnlen,evalue,bits"

    def __init__(self, work: Path, sensitivity: str) -> None:
        super().__init__(work)
        self.bin = os.environ.get("MMSEQS_BIN", "")
        self.sensitivity = sensitivity

    def database(self, name: str, proteins: dict[str, str]) -> Path:
        path = self.work / f"{name}.mmseqs"
        subprocess.run(
            [self.program("mmseqs"), "createdb", "-v", "1"]
            + [self.fasta(name, proteins), path],
            check=True,
        )
        return path

    def search(self, query: Path, database: Path) -> Iterator[list[str]]:
        out = self.work / "hits.m8"
        subprocess.run(
            [self.program("mmseqs"), "easy-search", "-v", "1"]
            + [query, database, out, self.work / "mmseqs_tmp"]
            + ["-s", self.sensitivity, "-e", members.EVALUE]
            + ["--max-accept", "50", "--threads", self.threads]
            + ["--format-output", self.FIELDS],
            check=True,
        )
        yield from table(out.read_text(encoding="utf-8"))
        out.unlink()


def aligner(spec: str, work: Path) -> members.Blast:
    """Return the aligner that a spec such as diamond:sensitive names."""
    name, _, option = spec.partition(":")
    if name == "blast" and not option:
        return members.Blast(work)
    if name == "diamond" and option:
        return Diamond(work, option)
    if name == "mmseqs" and option:
        return MMseqs(work, option)
    raise ValueError(f"unknown aligner {spec}")


class Timed:
    """Wrap an aligner and add up the seconds of its databases and searches."""

    def __init__(self, inner: members.Blast) -> None:
        self.inner = inner
        self.seconds = 0.0

    def fasta(self, name: str, proteins: dict[str, str], ids=None) -> Path:
        return self.inner.fasta(name, proteins, ids)

    def database(self, name: str, proteins: dict[str, str]) -> Path:
        began = time.monotonic()
        path = self.inner.database(name, proteins)
        self.seconds += time.monotonic() - began
        return path

    def search(self, query: Path, database: Path) -> list[list[str]]:
        began = time.monotonic()
        hits = list(self.inner.search(query, database))
        self.seconds += time.monotonic() - began
        return hits

    def lap(self) -> float:
        """Return the seconds since the last lap."""
        seconds, self.seconds = self.seconds, 0.0
        return seconds


def compare(kept: set[str], baseline: set[str]) -> list[int]:
    """Return the kept, same, missed, and extra counts against a baseline."""
    return [
        len(kept),
        len(kept & baseline),
        len(baseline - kept),
        len(kept - baseline),
    ]


def run(
    spec: str,
    manifest: dict,
    bundles: list[str],
    work: Path,
    loaded: dict,
) -> Iterator[tuple[str, str, float, set[str]]]:
    """Run one aligner on the bundles.

    Yield the bundle, the category, the seconds, and the kept genes. The
    human and outgroup databases get the bundle "" and the category
    "shared databases".
    """
    references = manifest["references"]
    resources = manifest["resources"]
    human_bundle = manifest["blast"]["human"]
    timed = Timed(aligner(spec, work))
    human_db = timed.database("human", loaded["human"])
    outgroups = []
    if any(references[bundle].get("plastid") for bundle in bundles):
        for name in ("cyanobacterium", "alphaproteobacterium"):
            proteins = members.fasta(resources[manifest["blast"][name]])
            outgroups.append(timed.database(name, proteins))
    yield "", "shared databases", timed.lap(), set()
    for number, bundle in enumerate(bundles, 1):
        log(f"{spec} bundle {number}/{len(bundles)} {bundle}")
        ref = references[bundle]
        target = loaded[bundle]
        target_db = timed.database("target", target)
        results = {}
        for category in ref["categories"]:
            path = members.ROOT / "bundles" / human_bundle / f"{category}.tsv"
            if not path.exists():
                continue
            group = {row[0]: row[1] for row in read_tsv(path)}
            rows = members.reciprocal(
                timed, group, loaded["human"], human_db, target, target_db
            )
            if ref.get("plastid"):
                rows = members.drop_plastid(timed, rows, ref, target, outgroups)
            results[category] = {row[0] for row in rows}
        seconds = timed.lap()
        log(f"{spec} {bundle} took {seconds:.1f}s")
        for category, kept in results.items():
            yield bundle, category, seconds, kept


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="A bundle whose members are blast. Without one, every such "
        "bundle is searched.",
    )
    cli.add_argument(
        "--aligners",
        nargs="+",
        default=DEFAULT,
        metavar="ALIGNER",
        help=f"The aligners to time. The first is the baseline. "
        f"(default: {' '.join(DEFAULT)})",
    )
    cli.add_argument("--out", type=Path, help="Also write the TSV to this path.")
    args = cli.parse_args()
    manifest = load_manifest()
    references = manifest["references"]
    bundles = args.bundles or [
        bundle for bundle, ref in references.items() if ref["members"] == "blast"
    ]
    for bundle in bundles:
        if references[bundle]["members"] != "blast":
            cli.error(f"{bundle} does not take its members from blast")

    log("reading proteomes")
    loaded = {"human": members.proteome(references[manifest["blast"]["human"]])}
    for bundle in bundles:
        loaded[bundle] = members.proteome(references[bundle])
    log(f"read {len(loaded)} proteomes")

    rows = []
    baseline: dict[tuple[str, str], set[str]] = {}
    totals = Counter()
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as scratch:
        for number, spec in enumerate(args.aligners, 1):
            log(f"aligner {number}/{len(args.aligners)} {spec}")
            work = Path(scratch) / spec.replace(":", "_")
            work.mkdir()
            timed_bundles = set()
            for bundle, category, seconds, kept in run(
                spec, manifest, bundles, work, loaded
            ):
                if bundle not in timed_bundles:
                    timed_bundles.add(bundle)
                    totals[spec] += seconds
                if number == 1:
                    baseline[bundle, category] = kept
                counts = compare(kept, baseline.get((bundle, category), set()))
                rows.append([spec, bundle, category, f"{seconds:.1f}", *counts])
            log(f"{spec} took {totals[spec]:.1f}s in all")

    print("\t".join(HEADER))
    for row in rows:
        print("\t".join(map(str, row)))
    if args.out:
        write_tsv(args.out, HEADER, rows)
    first = totals[args.aligners[0]]
    for spec in args.aligners:
        speedup = first / totals[spec] if totals[spec] else float("nan")
        log(f"total {spec} {totals[spec]:.1f}s, {speedup:.1f}x the baseline")


if __name__ == "__main__":
    main()
