# SPDX-License-Identifier: GPL-3.0-or-later
# /// script
# requires-python = ">=3.10"
# dependencies = ["pycurl>=7.45", "ruamel.yaml>=0.18"]
# ///
"""Count the eukaryote genomes of Ensembl and RefSeq for each species.

The script downloads the species lists of Ensembl, Ensembl Genomes, and
Ensembl Rapid Release. It also downloads the RefSeq assembly summary and
the NCBI taxonomy into raw/survey/. The NCBI taxonomy rolls each taxon ID
up to its species. A species with several strains or assemblies thus
counts once. Taxa outside Eukaryota are dropped.

The output directory gets two files. species.tsv has one row for each
species. It gives the number of genomes in each source and the RefSeq
reference assembly. summary.tsv counts the species of each clade in each
source and in both. The summary is also printed.

--cached reuses the files in raw/survey/ instead of downloading them.

libcurl downloads the files. A failed transfer resumes where it stopped.
Each file gets up to ten attempts.

Progress goes to stderr. Each line starts with the time since the start.
A download reports its progress every 15 seconds.

examples:
  uv run scripts/survey.py
  uv run scripts/survey.py --cached --out survey
"""

import csv
import io
import json
import os
import sys
import tarfile
import time
from collections import Counter
from collections.abc import Iterable, Iterator
from pathlib import Path

import pycurl

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import RAW, ROOT, parser, write_tsv  # noqa: E402

SOURCES = {
    "ensembl.txt": "https://ftp.ensembl.org/pub/current/species_EnsemblVertebrates.txt",
    "ensemblgenomes.txt": "https://ftp.ensemblgenomes.ebi.ac.uk/pub/current/species.txt",
    "rapid_release.json": "https://ftp.ensembl.org/pub/rapid-release/species_metadata.json",
    "assembly_summary_refseq.txt": "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt",
    "taxdump.tar.gz": "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz",
}

# Seconds between the progress reports of a download.
PROGRESS = 15

ATTEMPTS = 10

# A transfer slower than LOW_SPEED bytes a second for LOW_TIME seconds
# fails. It then resumes.
LOW_SPEED = 1024
LOW_TIME = 60

START = time.monotonic()

EUKARYOTA = 2759

# The first clade on the path to the root wins. Eukaryota catches the rest.
CLADES = {
    40674: "mammals",
    7742: "other vertebrates",
    33208: "invertebrates",
    33090: "plants",
    4751: "fungi",
    EUKARYOTA: "other eukaryotes",
}

COLUMNS = ["ensembl", "rapid_release", "refseq", "refseq_annotated"]

HEADER = [
    "species_taxid",
    "name",
    "clade",
    *COLUMNS,
    "refseq_reference",
]

SUMMARY = [
    "clade",
    "species",
    "ensembl",
    "ensembl_any",
    "refseq",
    "refseq_annotated",
    "both",
    "ensembl_only",
    "refseq_only",
    "annotated_both",
    "annotated_either",
]


def dmp_fields(line: str) -> list[str]:
    """Return the fields of a line of a taxdump file."""
    return line.rstrip("\n").removesuffix("\t|").split("\t|\t")


class Taxonomy:
    """The NCBI taxonomy tree, read from taxdump.tar.gz."""

    def __init__(
        self,
        nodes: Iterable[str],
        names: Iterable[str] = (),
        merged: Iterable[str] = (),
    ):
        self.parent, self.rank, self.name, self.merged = {}, {}, {}, {}
        for fields in map(dmp_fields, nodes):
            taxid = int(fields[0])
            self.parent[taxid], self.rank[taxid] = int(fields[1]), fields[2]
        for fields in map(dmp_fields, names):
            if fields[3] == "scientific name":
                self.name[int(fields[0])] = fields[1]
        for fields in map(dmp_fields, merged):
            self.merged[int(fields[0])] = int(fields[1])

    @classmethod
    def from_dump(cls, path: Path) -> "Taxonomy":
        def lines(archive, member):
            handle = archive.extractfile(member)
            return io.TextIOWrapper(handle, encoding="utf-8")

        with tarfile.open(path) as archive:
            return cls(
                lines(archive, "nodes.dmp"),
                lines(archive, "names.dmp"),
                lines(archive, "merged.dmp"),
            )

    def place(self, taxid: int) -> tuple[int | None, str | None]:
        """Return the species and the clade of a taxon.

        The clade is None outside Eukaryota and for an unknown taxon. The
        species is None for a taxon above the species rank.
        """
        node = self.merged.get(taxid, taxid)
        species = None
        while node in self.parent:
            if species is None and self.rank[node] == "species":
                species = node
            if node in CLADES:
                return species, CLADES[node]
            if self.parent[node] == node:
                break
            node = self.parent[node]
        return None, None


def ensembl_taxa(lines: Iterable[str]) -> Iterator[int]:
    """Yield the taxon ID of each genome of an Ensembl species file."""
    for row in csv.reader(lines, delimiter="\t"):
        if row and not row[0].startswith("#"):
            yield int(row[3])


def rapid_release_taxa(text: str) -> Iterator[int]:
    """Yield the taxon ID of each genome of the Rapid Release metadata."""
    for genome in json.loads(text):
        yield int(genome["taxonomy_id"])


def refseq_genomes(lines: Iterable[str]) -> Iterator[tuple[int, str, bool, bool]]:
    """Yield the latest assemblies of the RefSeq assembly summary.

    Each is a species taxon ID, an accession, whether it is the reference
    genome, and whether NCBI RefSeq annotated it.
    """
    for row in csv.reader(lines, delimiter="\t"):
        if not row or row[0].startswith("#") or row[10] != "latest":
            continue
        yield int(row[6]), row[0], row[4] == "reference genome", (
            "NCBI RefSeq" in row[31]
        )


class Survey:
    """The genome counts of each species, joined across sources."""

    def __init__(self, taxonomy: Taxonomy):
        self.taxonomy = taxonomy
        self.counts: dict[int, Counter] = {}
        self.clade: dict[int, str] = {}
        self.reference: dict[int, str] = {}
        self.unplaced = Counter()

    def add(self, taxid: int, column: str) -> int | None:
        """Count a genome of a taxon in a column and return its species."""
        species, clade = self.taxonomy.place(taxid)
        if clade is None:
            return None
        if species is None:
            self.unplaced[column] += 1
            return None
        self.counts.setdefault(species, Counter())[column] += 1
        self.clade[species] = clade
        return species

    def add_refseq(
        self, genomes: Iterable[tuple[int, str, bool, bool]]
    ) -> tuple[int, int]:
        """Count RefSeq genomes. Return how many were read and kept."""
        read = kept = 0
        for taxid, accession, reference, annotated in genomes:
            read += 1
            species = self.add(taxid, "refseq")
            if species is None:
                continue
            kept += 1
            if annotated:
                self.counts[species]["refseq_annotated"] += 1
            if reference:
                self.reference[species] = accession
        return read, kept

    def rows(self) -> Iterator[list]:
        for species in sorted(self.counts):
            counts = self.counts[species]
            yield [
                species,
                self.taxonomy.name.get(species, ""),
                self.clade[species],
                *(counts[column] for column in COLUMNS),
                self.reference.get(species, ""),
            ]

    def summary(self) -> list[list]:
        """Count the species of each clade in each source and in both."""
        totals = {clade: Counter() for clade in [*CLADES.values(), "total"]}
        for species, counts in self.counts.items():
            ensembl = bool(counts["ensembl"] or counts["rapid_release"])
            refseq = bool(counts["refseq"])
            annotated = bool(counts["refseq_annotated"])
            flags = {
                "species": True,
                "ensembl": bool(counts["ensembl"]),
                "ensembl_any": ensembl,
                "refseq": refseq,
                "refseq_annotated": annotated,
                "both": ensembl and refseq,
                "ensembl_only": ensembl and not refseq,
                "refseq_only": refseq and not ensembl,
                "annotated_both": ensembl and annotated,
                "annotated_either": ensembl or annotated,
            }
            for clade in (self.clade[species], "total"):
                totals[clade].update(key for key, on in flags.items() if on)
        return [
            [clade, *(counts[key] for key in SUMMARY[1:])]
            for clade, counts in totals.items()
        ]


def log(message: str) -> None:
    """Print a progress line to stderr after the time since the start."""
    elapsed = int(time.monotonic() - START)
    print(
        f"[{elapsed // 60:3d}m{elapsed % 60:02d}s] {message}",
        file=sys.stderr,
        flush=True,
    )


def megabytes(path: Path) -> str:
    size = path.stat().st_size if path.exists() else 0
    return f"{size / 1e6:.1f} MB"


def reporter(path: Path, offset: int):
    """Return a libcurl progress callback that logs every PROGRESS seconds.

    libcurl counts the bytes of this attempt. The offset adds the bytes
    of the earlier attempts.
    """
    last = time.monotonic()

    def progress(total, now, _up_total, _up_now):
        nonlocal last
        if time.monotonic() - last < PROGRESS:
            return 0
        last = time.monotonic()
        have = (offset + now) / 1e6
        if total:
            log(f"  {path.name} {have:.1f} of {(offset + total) / 1e6:.1f} MB")
        else:
            log(f"  {path.name} {have:.1f} MB so far")
        return 0

    return progress


def fetch(url: str, path: Path) -> None:
    """Download a URL to a path with libcurl.

    libcurl fails a transfer that ends short of its announced length. The
    next attempt resumes from the end of the file. A server that ignores
    the range makes the next attempt start over.
    """
    path.write_bytes(b"")
    for attempt in range(1, ATTEMPTS + 1):
        offset = path.stat().st_size
        curl = pycurl.Curl()
        try:
            with open(path, "ab") as handle:
                curl.setopt(pycurl.URL, url)
                curl.setopt(pycurl.WRITEDATA, handle)
                curl.setopt(pycurl.FOLLOWLOCATION, True)
                curl.setopt(pycurl.FAILONERROR, True)
                curl.setopt(pycurl.RESUME_FROM_LARGE, offset)
                curl.setopt(pycurl.LOW_SPEED_LIMIT, LOW_SPEED)
                curl.setopt(pycurl.LOW_SPEED_TIME, LOW_TIME)
                curl.setopt(pycurl.NOPROGRESS, False)
                curl.setopt(pycurl.XFERINFOFUNCTION, reporter(path, offset))
                curl.perform()
            return
        except pycurl.error as error:
            code, message = error.args
            if attempt == ATTEMPTS:
                raise
            if code == pycurl.E_RANGE_ERROR:
                path.write_bytes(b"")
            log(f"  attempt {attempt} failed at {megabytes(path)}. {message}")
        finally:
            curl.close()
        time.sleep(attempt)


def download(directory: Path, cached: bool) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for number, (name, url) in enumerate(SOURCES.items(), 1):
        path = directory / name
        step = f"download {number}/{len(SOURCES)}"
        if cached and path.exists():
            log(f"{step} cached {name} ({megabytes(path)})")
            continue
        log(f"{step} fetching {url}")
        part = path.with_name(f"{name}.{os.getpid()}.part")
        began = time.monotonic()
        fetch(url, part)
        part.replace(path)
        seconds = time.monotonic() - began
        log(f"{step} fetched {name} ({megabytes(path)} in {seconds:.0f}s)")


def tally(result: Survey, taxa: Iterable[int], column: str, name: str) -> None:
    """Count the genomes of a source and report how many were kept."""
    read = kept = 0
    for taxid in taxa:
        read += 1
        kept += result.add(taxid, column) is not None
    log(f"read {name}: {read} genomes, kept {kept} eukaryote ones")


def survey(directory: Path) -> Survey:
    log("reading taxdump.tar.gz")
    taxonomy = Taxonomy.from_dump(directory / "taxdump.tar.gz")
    log(f"read taxdump.tar.gz: {len(taxonomy.parent)} taxa")
    result = Survey(taxonomy)
    for name in ("ensembl.txt", "ensemblgenomes.txt"):
        with open(directory / name, encoding="utf-8") as handle:
            tally(result, ensembl_taxa(handle), "ensembl", name)
    text = (directory / "rapid_release.json").read_text(encoding="utf-8")
    tally(result, rapid_release_taxa(text), "rapid_release", "rapid_release.json")
    name = "assembly_summary_refseq.txt"
    with open(directory / name, encoding="utf-8") as handle:
        read, kept = result.add_refseq(refseq_genomes(handle))
    log(f"read {name}: {read} genomes, kept {kept} eukaryote ones")
    log(f"joined {len(result.counts)} species")
    return result


def main() -> None:
    cli = parser(__doc__)
    cli.add_argument(
        "--out",
        type=Path,
        default=ROOT / "survey",
        help="The directory of species.tsv and summary.tsv. (default: survey)",
    )
    cli.add_argument(
        "--cached",
        action="store_true",
        help="Reuse the downloads in raw/survey/.",
    )
    args = cli.parse_args()
    directory = RAW / "survey"
    download(directory, args.cached)
    result = survey(directory)
    count = write_tsv(args.out / "species.tsv", HEADER, result.rows())
    log(f"wrote {count} species to {args.out / 'species.tsv'}")
    summary = result.summary()
    write_tsv(args.out / "summary.tsv", SUMMARY, summary)
    log(f"wrote {args.out / 'summary.tsv'}")
    for column, n in sorted(result.unplaced.items()):
        log(f"skipped {n} {column} genomes above the species rank")
    print("\t".join(SUMMARY))
    for row in summary:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
