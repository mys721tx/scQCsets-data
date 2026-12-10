# SPDX-License-Identifier: GPL-3.0-or-later
"""Build many bundles at once with downloads that stream into BLAST.

TARGET is a taxid or a bundle ID. --bundles FILE reads one more bundle
ID from each line of FILE. Give either taxids or bundles.

Without a target the species come from survey/species.tsv. survey.py
writes it. Only species with a RefSeq genome are taken. add.py needs a
RefSeq accession.

Each bundle passes through two pools of jobs.

  1. The download pool runs download.py on one bundle per job. It has
     --downloads jobs. The default of 2 is polite to EBI and NCBI.
     download.py waits out a server that refuses connections anyway.
  2. The compute pool takes each bundle once its files are in raw/. It
     has --compute jobs. Each runs members.py on its bundle. It then runs
     build.py and fixture.py.

fixture.py writes the bundle's rows of the test fixture to raw/fixture/.
The batch merges them into fixture/genomes.tsv when it ends. A run that
stops early leaves them for the next merge.

--fixture-only runs fixture.py alone in the compute pool. It needs the
lists in bundles/ to be built. Without a target it takes every bundle of
references/. Its status goes to raw/batch/fixture.tsv instead. It fetches
only the annotation of each bundle. That is the one file fixture.py reads.

A bundle whose files are all in raw/ skips the download pool. Its compute
job runs download.py first. That checks the files and fetches any that
fail. A relayed or kept download then waits for no download slot.

A species first runs update.py --add-only in the download pool. Its new
bundles then join the download queue.

Each pool takes only from the queue before it. The download pool runs
whenever a bundle is left to fetch. Downloaded bundles wait in a queue
of any length until a compute job is free. Downloads are the slow part
of a batch.

A bundle whose members are blast passes --human-db to members.py. The
human proteins and their BLAST database are built once for the whole
batch. They go in raw/batch/human-db/. The curated references of blast
get theirs in raw/batch/reference-db/.

Another member source refreshes its whole snapshot. Two bundles of one
such source never run at once.

Each job logs to raw/batch/logs/. A bundle logs to BUNDLE.log and a
species to TAXID.log.

raw/batch/bundles.tsv records the status, last step, and time of each
bundle that ends. raw/batch/status.tsv records each species that ends.
A species ends with its last bundle.

A new run skips the bundles and species that ended well. It tries the
failed ones again unless --skip-failed is given. Delete both files to
build the same bundles again.

Ctrl-C stops the running jobs. The next run resumes them. download.py
keeps the files that match their checksums.

The human reference, the curated references of blast, and the
resources are fetched once before the bundles start.

Each built bundle then has its downloads deleted from raw/. The
resources and those references stay. So do the files of the bundles
that wait or run. A failed bundle keeps its files for the next run.
--keep-raw keeps them all.

Progress goes to stderr. A line is printed when a bundle starts to
compute and when it ends. A species prints a line when it is added and
when it ends.

Every minute a line gives the counts and the time left. It also gives
the size of raw/, and the step and the last log line of each running
job.

Run check.py once the batch ends.

environment:
  BLAST_BIN  The BLAST+ directory. Set it when blastp is not on the PATH.
  THREADS    The BLAST threads of each compute job. The default is the
             number of CPUs divided by --compute.

examples:
  uv run scripts/batch.py --compute 8
  uv run scripts/batch.py --clade mammals --limit 20
  uv run scripts/batch.py 9544 9598
  THREADS=8 uv run scripts/batch.py --compute 8 --bundles todo.txt
"""

import asyncio
import contextlib
import csv
import datetime
import itertools
import os
import subprocess
import sys
import time
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common  # noqa: E402
import members  # noqa: E402
from common import clock, log  # noqa: E402

import fixture  # noqa: E402

SCRIPTS = Path(__file__).resolve().parent
STATUS_HEADER = ["taxid", "name", "clade", "status", "seconds", "bundles", "ended"]
BUNDLE_HEADER = ["bundle", "taxid", "status", "step", "seconds", "ended"]
# The fewest seconds between progress reports.
POLL = 1.0


@dataclass
class Species:
    taxid: str
    name: str = ""
    clade: str = ""


@dataclass
class Job:
    """One species to add, or one bundle to download or compute.

    steps holds the commands still to run. Each is a script of this
    directory with its arguments. They run one after another in the
    same log.
    """

    kind: str
    name: str
    steps: list[list[str]]
    log: Path
    process: asyncio.subprocess.Process | None = None
    script: str = ""
    source: str | None = None
    began: float = field(default_factory=time.monotonic)


def select(path: Path, clades: list[str], limit: int | None) -> list[Species]:
    """Return the species of survey.py output that have a RefSeq genome."""
    with open(path, encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    chosen = [
        Species(row["species_taxid"], row["name"], row["clade"])
        for row in rows
        if int(row["refseq"]) and (not clades or row["clade"] in clades)
    ]
    return chosen[:limit] if limit else chosen


def read_status(path: Path, key: str = "taxid") -> dict[str, str]:
    """Return the last status of each key in a status file."""
    if not path.exists():
        return {}
    with open(path, encoding="utf-8") as handle:
        return {
            row[key]: row["status"] for row in csv.DictReader(handle, delimiter="\t")
        }


def append_row(path: Path, header: list[str], row: list[str]) -> None:
    """Append a row and the time to a status file. A new file gets a header."""
    new = not path.exists()
    with open(path, "a", encoding="utf-8") as handle:
        if new:
            handle.write("\t".join(header) + "\n")
        ended = datetime.datetime.now().isoformat(timespec="seconds")
        handle.write("\t".join([*row, ended]) + "\n")


def write_status(
    path: Path, species: Species, status: str, seconds: float, bundles: list[str]
) -> None:
    """Append the end of a species to the status file."""
    row = [species.taxid, species.name, species.clade, status]
    append_row(path, STATUS_HEADER, row + [f"{seconds:.0f}", " ".join(bundles)])


def write_bundle(
    path: Path, bundle: str, taxid: str, status: str, script: str, seconds: float
) -> None:
    """Append the end of a bundle to the bundle status file."""
    row = [bundle, taxid, status, script, f"{seconds:.0f}"]
    append_row(path, BUNDLE_HEADER, row)


def read_bundles(path: Path) -> list[str]:
    """Return the bundle IDs on the lines of a file. Blank lines are skipped."""
    with open(path, encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def last_lines(path: Path, size: int = 4096) -> list[str]:
    """Return the last lines of a file without reading all of it."""
    try:
        with open(path, "rb") as handle:
            handle.seek(0, os.SEEK_END)
            handle.seek(max(0, handle.tell() - size))
            text = handle.read().decode("utf-8", "replace")
    except OSError:
        return []
    return [line for line in text.splitlines() if line.strip()]


def step(path: Path) -> tuple[str, str]:
    """Return the running script and the last line of a job's log.

    The job and update.py write "$ SCRIPT ARGS" before each step.
    """
    lines = last_lines(path)
    script = next(
        (
            line.split()[1].rsplit("/", 1)[-1]
            for line in reversed(lines)
            if line.startswith("$ ")
        ),
        "update.py",
    )
    return script, (lines[-1] if lines else "")


def bundles_of(path: Path) -> list[str]:
    """Return the bundles of the Bundles line of an update.py --add-only log."""
    for line in reversed(last_lines(path, 1 << 16)):
        if line.startswith("Bundles:"):
            return line.split()[1:]
    return []


def search_bundles(manifest: dict) -> list[str]:
    """Return the human reference and the curated references of blast."""
    blast = manifest["blast"]
    return [
        blast["human"],
        *(entry["bundle"] for entry in blast.get("references") or []),
    ]


def shared_paths(manifest: dict) -> set[Path]:
    """Return the raw/ paths of the resources and of the search references."""
    entries = list(manifest["resources"].values())
    for bundle in search_bundles(manifest):
        entries += manifest["references"][bundle]["files"].values()
    return {common.local_path(entry) for entry in entries}


def bundle_paths(manifest: dict, bundle: str) -> set[Path]:
    """Return the raw/ paths that building a bundle reads.

    They are its own files and those of the bundle its xref_bridge names.
    """
    references = manifest["references"]
    ref = references[bundle]
    entries = list(ref["files"].values())
    if (bridge := ref.get("xref_bridge")) and bridge in references:
        entries += references[bridge]["files"].values()
    return {common.local_path(entry) for entry in entries}


def prune(bundles: list[str], others: Iterable[str] = ()) -> int:
    """Delete the raw/ files of bundles. Return the number of bytes freed.

    The resources and the search references stay. Every bundle needs them.
    The files of the others stay too. They are the bundles that wait or
    run.

    A file that a later bundle shares is fetched again when that bundle
    needs it.
    """
    if not bundles:
        return 0
    manifest = common.load_manifest()
    keep = shared_paths(manifest)
    for other in others:
        keep |= bundle_paths(manifest, other)
    freed = 0
    for bundle in bundles:
        for entry in manifest["references"][bundle]["files"].values():
            path = common.local_path(entry)
            if path not in keep and path.exists():
                freed += path.stat().st_size
                path.unlink()
    return freed


def raw_size() -> int:
    """Return the bytes of the files in raw/."""
    return sum(path.stat().st_size for path in common.RAW.rglob("*") if path.is_file())


def prefetch(directory: Path) -> None:
    """Fetch the search references and the resources once for every bundle."""
    bundles = search_bundles(common.load_manifest())
    path = directory / "prefetch.log"
    log(f"fetching the resources and {len(bundles)} search references. Log in {path}")
    with open(path, "w", encoding="utf-8") as handle:
        subprocess.run(
            [sys.executable, str(SCRIPTS / "download.py"), "--resources", *bundles],
            check=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
        )
    log("fetched the resources")


def label(species: Species) -> str:
    """Return the taxid, name, and clade of a species that are known."""
    text = f"{species.taxid} {species.name}".strip()
    return f"{text} ({species.clade})" if species.clade else text


class Progress:
    """Count the species or bundles and estimate the time left."""

    def __init__(self, total: int, noun: str = "") -> None:
        self.total, self.noun = total, noun
        self.ok = self.failed = 0
        self.began = time.monotonic()

    def end(self, ok: bool) -> None:
        self.ok += ok
        self.failed += not ok

    def line(self, state: str) -> str:
        done = self.ok + self.failed
        noun = f" {self.noun}" if self.noun else ""
        text = f"{done}/{self.total}{noun} done, {self.failed} failed, {state}"
        if done and done < self.total:
            # The rest end at the rate seen so far.
            rate = done / (time.monotonic() - self.began)
            text += f", about {clock((self.total - done) / rate)} left"
        return text


class Line(asyncio.Queue):
    """An asyncio queue whose waiting items can be read."""

    def __iter__(self):
        return iter(list(self._queue))


class Fetches(asyncio.PriorityQueue):
    """The download queue. A bundle goes before a species to add."""

    def __iter__(self):
        return iter(sorted(self._queue))


class Pipeline:
    """Stream species and bundles through the download and compute pools.

    Each pool is a set of asyncio workers. The download workers take
    from the download queue. They add species and download bundles. A
    downloaded bundle goes into the ready queue. The compute workers take
    from the ready queue. They search and build each bundle. A pool waits
    only on the queue before it.
    """

    def __init__(
        self, args, directory: Path, species: list[Species], bundles: list[str]
    ) -> None:
        self.args = args
        self.logs = directory / "logs"
        self.bundle_status = directory / status_name(args)
        self.species_status = directory / "status.tsv"
        self.human_db = directory / "human-db"
        self.human_built = False
        self.env = {**os.environ, "PYTHONUNBUFFERED": "1"}
        cpus = os.cpu_count() or 1
        self.env.setdefault("THREADS", str(max(1, cpus // args.compute)))
        self.by_species = bool(species)
        self.species = {one.taxid: one for one in species}
        self.order = itertools.count()
        self.fetches = Fetches()
        self.ready = Line()
        # The ready bundles whose files were in raw/ before any download.
        self.local: set[str] = set()
        self.running: list[Job] = []
        self.sources: dict[str, str | None] = {}
        # A source other than blast rewrites a whole snapshot. Every bundle of
        # the source reads it. Its bundles compute one at a time.
        self.locks: dict[str, asyncio.Lock] = {}
        self.human_lock = asyncio.Lock()
        self.owner: dict[str, str] = {}
        self.left: dict[str, set[str]] = {}
        self.built: dict[str, list[str]] = {}
        self.lost: set[str] = set()
        self.began: dict[str, float] = {}
        self.species_began: dict[str, float] = {}
        self.bundles = Counter()
        for one in species:
            self.fetches.put_nowait((1, next(self.order), "add", one.taxid))
        self.queue(bundles)
        if species:
            self.progress = Progress(len(species), "species")
        else:
            self.progress = Progress(len(bundles), "bundles")

    def download_step(self, bundle: str) -> list[str]:
        """Return the download.py step of a bundle."""
        files = ["--file", "annotation"] if self.args.fixture_only else []
        return ["download.py", *files, bundle]

    def queue(self, bundles: list[str]) -> None:
        """Queue bundles for download.

        A bundle whose files are all in raw/ is ready at once. Its compute
        job checks them.
        """
        if not bundles:
            return
        references = common.load_manifest()["references"]
        for bundle in bundles:
            files = references[bundle]["files"]
            if self.args.fixture_only:
                files = {key: files[key] for key in ("annotation",) if key in files}
            paths = [common.local_path(entry) for entry in files.values()]
            if paths and all(path.exists() for path in paths):
                self.began.setdefault(bundle, time.monotonic())
                self.local.add(bundle)
                self.ready.put_nowait(bundle)
            else:
                self.fetches.put_nowait((0, next(self.order), "download", bundle))

    def queued(self) -> list[str]:
        """Return the bundles that wait for a download worker."""
        return [name for _, _, kind, name in self.fetches if kind == "download"]

    def kinds(self) -> Counter:
        return Counter(job.kind for job in self.running)

    def state(self) -> str:
        """Return the jobs and queues in words."""
        kinds = self.kinds()
        parts = []
        if self.by_species:
            parts.append(
                f"{self.bundles['ok']} bundles built, {self.bundles['failed']} failed"
            )
            parts.append(f"{kinds['add']} adding")
        parts += [
            f"{kinds['download']} downloading",
            f"{len(self.queued())} queued",
            f"{self.ready.qsize()} downloaded",
            f"{kinds['compute']} computing",
        ]
        return ", ".join(parts)

    def source(self, bundle: str) -> str | None:
        """Return the member source of a bundle. A mito bundle has None."""
        if bundle not in self.sources:
            ref = common.yaml().load(common.REFERENCES / f"{bundle}.yaml")
            self.sources[bundle] = ref.get("members")
        return self.sources[bundle]

    async def run_job(
        self, kind: str, name: str, steps: list[list[str]], fresh: bool
    ) -> tuple[Job, bool]:
        """Run the steps of a job one after another in its log.

        Return the job and whether every step ended well. A step that
        fails ends the job. A cancelled job stops its running step.
        """
        path = self.logs / f"{name}.log"
        path.parent.mkdir(parents=True, exist_ok=True)
        if fresh:
            path.write_text("", encoding="utf-8")
        job = Job(kind, name, steps, path)
        self.running.append(job)
        try:
            while job.steps:
                command = job.steps.pop(0)
                job.script = command[0]
                with open(job.log, "a", encoding="utf-8") as handle:
                    handle.write("$ " + " ".join(command) + "\n")
                    handle.flush()
                    job.process = await asyncio.create_subprocess_exec(
                        sys.executable,
                        str(SCRIPTS / command[0]),
                        *command[1:],
                        stdout=handle,
                        stderr=subprocess.STDOUT,
                        env=self.env,
                    )
                    try:
                        await job.process.wait()
                    except asyncio.CancelledError:
                        with contextlib.suppress(ProcessLookupError):
                            job.process.terminate()
                        # A second cancel must not leave the step running.
                        while job.process.returncode is None:
                            with contextlib.suppress(asyncio.CancelledError):
                                await job.process.wait()
                        raise
                if job.process.returncode != 0:
                    return job, False
            return job, True
        finally:
            self.running.remove(job)

    async def build_human(self) -> None:
        """Build the BLAST databases of the search references once for the batch."""
        async with self.human_lock:
            if self.human_built:
                return
            await asyncio.to_thread(self.build_references)
            self.human_built = True

    def build_references(self) -> None:
        manifest = common.load_manifest()
        log(f"building the human BLAST database in {self.human_db}")
        members.shared_human(self.human_db, manifest)
        for bundle in search_bundles(manifest)[1:]:
            directory = members.reference_directory(self.human_db, bundle)
            log(f"building the BLAST database of {bundle} in {directory}")
            members.shared_proteome(directory, manifest, bundle, "reference")
        log("built the search databases")

    async def fetcher(self) -> None:
        """Add species and download bundles from the download queue."""
        while True:
            _, _, kind, name = await self.fetches.get()
            try:
                if kind == "add":
                    log(f"add {label(self.species[name])}")
                    command = ["update.py", "--add-only", name]
                    job, ok = await self.run_job("add", name, [command], True)
                    self.end_add(job, ok)
                    continue
                self.began.setdefault(name, time.monotonic())
                command = self.download_step(name)
                job, ok = await self.run_job("download", name, [command], True)
                if ok:
                    self.ready.put_nowait(name)
                else:
                    self.end_bundle(job, False)
            finally:
                self.fetches.task_done()

    async def computer(self) -> None:
        """Search and build the bundles of the ready queue."""
        while True:
            bundle = await self.ready.get()
            try:
                # A fixture-only run reads no snapshot.
                source = None if self.args.fixture_only else self.source(bundle)
                if source in ("blast", None):
                    await self.compute(bundle, source)
                else:
                    async with self.locks.setdefault(source, asyncio.Lock()):
                        await self.compute(bundle, source)
            finally:
                self.ready.task_done()

    async def compute(self, bundle: str, source: str | None) -> None:
        steps = []
        # A local bundle had no download job. Its log starts here.
        local = bundle in self.local
        if local:
            self.local.discard(bundle)
            steps.append(self.download_step(bundle))
        if source == "blast":
            await self.build_human()
            steps.append(
                ["members.py", "blast", bundle, "--human-db", str(self.human_db)]
            )
        elif source:
            steps.append(["members.py", source])
        if not self.args.fixture_only:
            steps.append(["build.py", bundle])
        steps.append(["fixture.py", bundle])
        waited = clock(time.monotonic() - self.began[bundle])
        log(f"compute {bundle}, {waited} after its download began")
        job, ok = await self.run_job("compute", bundle, steps, local)
        self.end_bundle(job, ok)

    def in_flight(self) -> list[str]:
        """Return the bundles that wait or run."""
        names = [job.name for job in self.running if job.kind != "add"]
        return self.queued() + list(self.ready) + names

    def end_species(self, taxid: str, ok: bool, began: float) -> None:
        species = self.species[taxid]
        seconds = time.monotonic() - began
        bundles = self.built.pop(taxid, [])
        status = "ok" if ok else "failed"
        write_status(self.species_status, species, status, seconds, bundles)
        self.progress.end(ok)
        word = "done" if ok else "FAILED"
        note = f"{len(bundles)} bundles built"
        log(
            f"{word} {label(species)} in {clock(seconds)}, {note}. {self.progress.line(self.state())}"
        )

    def end_add(self, job: Job, ok: bool) -> None:
        species = self.species[job.name]
        if not ok:
            _, last = step(job.log)
            log(f"FAILED to add {label(species)}. See {job.log}. {last}")
            self.end_species(job.name, False, job.began)
            return
        bundles = bundles_of(job.log)
        log(f"added {label(species)}, {len(bundles)} bundles to build")
        if not bundles:
            self.end_species(job.name, True, job.began)
            return
        self.species_began[job.name] = job.began
        self.left[job.name] = set(bundles)
        self.built[job.name] = []
        for bundle in bundles:
            self.owner[bundle] = job.name
        self.queue(bundles)

    def end_bundle(self, job: Job, ok: bool) -> None:
        bundle = job.name
        seconds = time.monotonic() - self.began.pop(bundle, job.began)
        taxid = self.owner.pop(bundle, "")
        status = "ok" if ok else "failed"
        write_bundle(self.bundle_status, bundle, taxid, status, job.script, seconds)
        self.bundles[status] += 1
        if not self.by_species:
            self.progress.end(ok)
        if ok:
            note = ""
            if not self.args.keep_raw:
                freed = prune([bundle], self.in_flight())
                note = f", freed {freed / 1e6:.0f} MB"
            log(
                f"done {bundle} in {clock(seconds)}{note}. {self.progress.line(self.state())}"
            )
        else:
            _, last = step(job.log)
            log(
                f"FAILED {bundle} in {job.script} after {clock(seconds)}. See {job.log}. {last}"
            )
        if taxid:
            if ok:
                self.built[taxid].append(bundle)
            else:
                self.lost.add(taxid)
            self.left[taxid].discard(bundle)
            if not self.left[taxid]:
                del self.left[taxid]
                failed = taxid in self.lost
                self.lost.discard(taxid)
                self.end_species(taxid, not failed, self.species_began.pop(taxid))

    def report(self) -> None:
        gigabytes = raw_size() / 1e9
        log(f"{self.progress.line(self.state())}, raw/ holds {gigabytes:.1f} GB")
        for job in self.running:
            script, last = step(job.log)
            elapsed = clock(time.monotonic() - job.began)
            log(f"  {job.name} {elapsed} in {script}: {last[:120]}")

    async def reporter(self) -> None:
        while True:
            await asyncio.sleep(max(self.args.every, POLL))
            self.report()

    async def work(self) -> Progress:
        """Run the workers until both queues are empty."""
        self.logs.mkdir(parents=True, exist_ok=True)
        workers = [
            *(asyncio.create_task(self.fetcher()) for _ in range(self.args.downloads)),
            *(asyncio.create_task(self.computer()) for _ in range(self.args.compute)),
            asyncio.create_task(self.reporter()),
        ]
        try:
            # A species adds its bundles before its add counts as done.
            # A download fills the ready queue before it counts as done.
            await self.fetches.join()
            await self.ready.join()
        except asyncio.CancelledError:
            log(f"stopping {len(self.running)} running jobs. The next run resumes them")
            raise
        finally:
            for worker in workers:
                worker.cancel()
            await asyncio.gather(*workers, return_exceptions=True)
        return self.progress

    def run(self) -> Progress:
        return asyncio.run(self.work())


def status_name(args) -> str:
    """Return the name of the bundle status file of a run."""
    return "fixture.tsv" if getattr(args, "fixture_only", False) else "bundles.tsv"


def merge_fixture() -> None:
    """Merge the fixture rows in raw/fixture/ into fixture/genomes.tsv."""
    if not any(fixture.PARTS.glob("**/*.tsv")):
        return
    out = common.ROOT / "fixture" / "genomes.tsv"
    log(f"merged the fixture rows. {out} holds {fixture.merge(out)} genes")


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "targets",
        nargs="*",
        metavar="TARGET",
        help="Run these taxids or bundles instead of the survey's species.",
    )
    cli.add_argument(
        "--bundles",
        type=Path,
        metavar="FILE",
        help="Also run the bundle IDs of FILE, one per line.",
    )
    cli.add_argument(
        "--species",
        type=Path,
        default=common.ROOT / "survey" / "species.tsv",
        help="The species table of survey.py. (default: survey/species.tsv)",
    )
    cli.add_argument(
        "--compute",
        type=int,
        default=8,
        help="Bundles that compute at once. (default: 8)",
    )
    cli.add_argument(
        "--downloads",
        type=int,
        default=2,
        help="Bundles that download at once. Adding a species counts as one. "
        "(default: 2)",
    )
    cli.add_argument(
        "--clade",
        action="append",
        default=[],
        help="Take only this clade of the survey, such as mammals. Repeat it for more.",
    )
    cli.add_argument("--limit", type=int, help="Take only the first N species.")
    cli.add_argument(
        "--skip-failed",
        action="store_true",
        help="Do not try failed species or bundles again.",
    )
    cli.add_argument(
        "--keep-raw",
        action="store_true",
        help="Keep the downloads of built bundles.",
    )
    cli.add_argument(
        "--fixture-only",
        action="store_true",
        help="Only write the fixture rows of built bundles. "
        "Without a target it takes every bundle.",
    )
    cli.add_argument(
        "--every",
        type=float,
        default=60,
        help="Seconds between progress reports. (default: 60)",
    )
    args = cli.parse_args()

    targets = list(args.targets)
    if args.bundles:
        targets += read_bundles(args.bundles)
    bundles = [target for target in targets if "/" in target]
    taxids = [target for target in targets if "/" not in target]
    if bundles and taxids:
        cli.error("give either taxids or bundles")
    known = common.load_manifest()["references"]
    if args.fixture_only:
        if taxids:
            cli.error("--fixture-only takes bundles, not taxids")
        bundles = bundles or list(known)
    if unknown := [bundle for bundle in bundles if bundle not in known]:
        cli.error(f"references/ lacks {' '.join(unknown)}")

    directory = common.RAW / "batch"
    directory.mkdir(parents=True, exist_ok=True)
    skip = {"ok", "failed"} if args.skip_failed else {"ok"}
    if bundles:
        status = read_status(directory / status_name(args), "bundle")
        queue = [bundle for bundle in bundles if status.get(bundle) not in skip]
        chosen, noun, species = bundles, "bundles", []
    else:
        if taxids:
            chosen = [Species(taxid) for taxid in taxids]
        else:
            chosen = select(args.species, args.clade, args.limit)
        status = read_status(directory / "status.tsv")
        species = [one for one in chosen if status.get(one.taxid) not in skip]
        queue, noun = species, "species"
    log(
        f"{len(chosen)} {noun} chosen, {len(chosen) - len(queue)} already ended, {len(queue)} to run. {args.downloads} download and {args.compute} compute at once"
    )
    if not queue:
        merge_fixture()
        return
    prefetch(directory)
    pipeline = Pipeline(args, directory, species, [] if species else queue)
    try:
        progress = pipeline.run()
    except KeyboardInterrupt:
        sys.exit(130)
    merge_fixture()
    path = pipeline.species_status if species else pipeline.bundle_status
    log(
        f"finished. {progress.ok} {noun} ok, {progress.failed} failed. Status in {path}"
    )
    sys.exit(1 if progress.failed else 0)


if __name__ == "__main__":
    main()
