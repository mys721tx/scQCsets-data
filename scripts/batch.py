# SPDX-License-Identifier: GPL-3.0-or-later
# /// script
# requires-python = ">=3.10"
# dependencies = ["ruamel.yaml>=0.18"]
# ///
"""Run update.py on many species at once.

The species come from survey/species.tsv, which survey.py writes. Only
species with a RefSeq genome are taken. add.py needs a RefSeq accession.
Taxids on the command line take their place.

Several species run at once. Each runs update.py with its output in
raw/batch/logs/TAXID.log. raw/batch/status.tsv records each species that
ends, with its status and its time. A new run skips the species that
ended well. It tries the failed ones again unless --skip-failed is given.
Ctrl-C stops the running species. update.py resumes them on the next run.

The human reference and the resources are fetched once before the
species start. Each finished species then has its downloads deleted from
raw/. The resources and the human reference stay. --keep-raw keeps them
all.

Progress goes to stderr. A line is printed when a species starts and
when it ends. Every minute a line gives the counts and the time left.
It also gives the size of raw/, and the step and the last log line of
each running species.

environment:
  BLAST_BIN  The BLAST+ directory. Set it when blastp is not on the PATH.
  THREADS    The BLAST threads of each species. The default is the
             number of CPUs divided by --jobs.

examples:
  uv run scripts/batch.py --jobs 8
  uv run scripts/batch.py --clade mammals --limit 20
  uv run scripts/batch.py 9544 9598
"""

import csv
import datetime
import os
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import common  # noqa: E402
from common import clock, log  # noqa: E402

SCRIPTS = Path(__file__).resolve().parent
STATUS_HEADER = ["taxid", "name", "clade", "status", "seconds", "bundles", "ended"]


@dataclass
class Species:
    taxid: str
    name: str = ""
    clade: str = ""


@dataclass
class Job:
    species: Species
    process: subprocess.Popen
    log: Path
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


def read_status(path: Path) -> dict[str, str]:
    """Return the last status of each taxid in the status file."""
    if not path.exists():
        return {}
    with open(path, encoding="utf-8") as handle:
        return {
            row["taxid"]: row["status"]
            for row in csv.DictReader(handle, delimiter="\t")
        }


def write_status(
    path: Path, species: Species, status: str, seconds: float, bundles: list[str]
) -> None:
    """Append the end of a species to the status file."""
    new = not path.exists()
    with open(path, "a", encoding="utf-8") as handle:
        if new:
            handle.write("\t".join(STATUS_HEADER) + "\n")
        ended = datetime.datetime.now().isoformat(timespec="seconds")
        row = [species.taxid, species.name, species.clade, status]
        row += [f"{seconds:.0f}", " ".join(bundles), ended]
        handle.write("\t".join(row) + "\n")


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
    """Return the running script and the last line of an update.py log.

    update.py writes "$ SCRIPT ARGS" before each step.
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
    """Return the bundles that the Commit line of an update.py log names."""
    for line in reversed(last_lines(path, 1 << 16)):
        if line.startswith("Commit:"):
            return [
                word.removeprefix("references/").removesuffix(".yaml")
                for word in line.split()[1:]
                if word.startswith("references/")
            ]
    return []


def shared_paths(manifest: dict) -> set[Path]:
    """Return the raw/ paths of the resources and of the human reference."""
    human = manifest["references"][manifest["blast"]["human"]]
    entries = [*manifest["resources"].values(), *human["files"].values()]
    return {common.local_path(entry) for entry in entries}


def prune(bundles: list[str]) -> int:
    """Delete the raw/ files of bundles. Return the number of bytes freed.

    The resources and the human reference stay. Every species needs them.
    The other references are not read. A file that another species shares
    is fetched again when that species needs it.
    """
    if not bundles:
        return 0
    manifest = common.load_manifest()
    keep = shared_paths(manifest)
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
    """Fetch the human reference and the resources once for every species."""
    human = common.load_manifest()["blast"]["human"]
    path = directory / "prefetch.log"
    log(f"fetching the resources and {human}. Log in {path}")
    with open(path, "w", encoding="utf-8") as handle:
        subprocess.run(
            [sys.executable, str(SCRIPTS / "download.py"), "--resources", human],
            check=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
        )
    log("fetched the resources")


def start(species: Species, logs: Path, env: dict) -> Job:
    path = logs / f"{species.taxid}.log"
    handle = open(path, "w", encoding="utf-8")
    process = subprocess.Popen(
        [sys.executable, str(SCRIPTS / "update.py"), species.taxid],
        stdout=handle,
        stderr=subprocess.STDOUT,
        env=env,
    )
    handle.close()
    return Job(species, process, path)


def label(species: Species) -> str:
    """Return the taxid, name, and clade of a species that are known."""
    text = f"{species.taxid} {species.name}".strip()
    return f"{text} ({species.clade})" if species.clade else text


class Progress:
    """Count the species and estimate the time left."""

    def __init__(self, total: int, jobs: int) -> None:
        self.total, self.jobs = total, jobs
        self.ok = self.failed = 0
        self.seconds: list[float] = []
        self.began = time.monotonic()

    def end(self, ok: bool, seconds: float) -> None:
        self.ok += ok
        self.failed += not ok
        self.seconds.append(seconds)

    def line(self, running: int) -> str:
        done = self.ok + self.failed
        text = f"{done}/{self.total} done, {self.failed} failed, {running} running"
        if self.seconds and done < self.total:
            # Species end at the rate seen so far.
            rate = done / (time.monotonic() - self.began)
            text += f", about {clock((self.total - done) / rate)} left"
        return text


def run(queue: list[Species], args, directory: Path) -> Progress:
    logs = directory / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    status_path = directory / "status.tsv"
    env = {**os.environ, "PYTHONUNBUFFERED": "1"}
    env.setdefault("THREADS", str(max(1, (os.cpu_count() or 1) // args.jobs)))
    progress = Progress(len(queue), args.jobs)
    pending = list(reversed(queue))
    running: list[Job] = []
    last_report = time.monotonic()
    try:
        while pending or running:
            while pending and len(running) < args.jobs:
                species = pending.pop()
                running.append(start(species, logs, env))
                log(f"start {label(species)}")
            time.sleep(1)
            for job in [job for job in running if job.process.poll() is not None]:
                running.remove(job)
                seconds = time.monotonic() - job.began
                ok = job.process.returncode == 0
                bundles = bundles_of(job.log) if ok else []
                write_status(
                    status_path, job.species, "ok" if ok else "failed", seconds, bundles
                )
                progress.end(ok, seconds)
                if ok:
                    note = f"{len(bundles)} bundles"
                    if not args.keep_raw and bundles:
                        note += f", freed {prune(bundles) / 1e6:.0f} MB"
                    log(
                        f"done {label(job.species)} in {clock(seconds)}, {note}. {progress.line(len(running))}"
                    )
                else:
                    _, last = step(job.log)
                    log(
                        f"FAILED {label(job.species)} in {clock(seconds)}. See {job.log}. {last}"
                    )
            if time.monotonic() - last_report >= args.every:
                last_report = time.monotonic()
                gigabytes = raw_size() / 1e9
                log(f"{progress.line(len(running))}, raw/ holds {gigabytes:.1f} GB")
                for job in running:
                    script, last = step(job.log)
                    elapsed = clock(time.monotonic() - job.began)
                    log(f"  {label(job.species)} {elapsed} in {script}: {last[:120]}")
    except KeyboardInterrupt:
        log(
            f"stopping {len(running)} running species. update.py resumes them next time"
        )
        for job in running:
            job.process.terminate()
        for job in running:
            job.process.wait()
        raise
    return progress


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument(
        "taxids",
        nargs="*",
        metavar="TAXID",
        help="Run these species instead of the survey's.",
    )
    cli.add_argument(
        "--species",
        type=Path,
        default=common.ROOT / "survey" / "species.tsv",
        help="The species table of survey.py. (default: survey/species.tsv)",
    )
    cli.add_argument(
        "--jobs", type=int, default=8, help="Species at once. (default: 8)"
    )
    cli.add_argument(
        "--clade",
        action="append",
        default=[],
        help="Take only this clade of the survey, such as mammals. Repeat it for more.",
    )
    cli.add_argument("--limit", type=int, help="Take only the first N species.")
    cli.add_argument(
        "--skip-failed", action="store_true", help="Do not try failed species again."
    )
    cli.add_argument(
        "--keep-raw",
        action="store_true",
        help="Keep the downloads of finished species.",
    )
    cli.add_argument(
        "--every",
        type=float,
        default=60,
        help="Seconds between progress reports. (default: 60)",
    )
    args = cli.parse_args()

    directory = common.RAW / "batch"
    directory.mkdir(parents=True, exist_ok=True)
    if args.taxids:
        chosen = [Species(taxid) for taxid in args.taxids]
    else:
        chosen = select(args.species, args.clade, args.limit)
    status = read_status(directory / "status.tsv")
    skip = {"ok", "failed"} if args.skip_failed else {"ok"}
    queue = [species for species in chosen if status.get(species.taxid) not in skip]
    log(
        f"{len(chosen)} species chosen, {len(chosen) - len(queue)} already ended, {len(queue)} to run with {args.jobs} at once"
    )
    if not queue:
        return
    prefetch(directory)
    try:
        progress = run(queue, args, directory)
    except KeyboardInterrupt:
        sys.exit(130)
    log(
        f"finished. {progress.ok} ok, {progress.failed} failed. Status in {directory / 'status.tsv'}"
    )
    sys.exit(1 if progress.failed else 0)


if __name__ == "__main__":
    main()
