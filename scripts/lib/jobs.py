# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the steps of a job in a process of its own.

A step is a function of this module with its arguments. update.py calls
the steps in turn. batch.py runs a job's steps in a spawned process
through start.

The process writes its output to the job's log. Its stdout and stderr
both go there. So does the output of programs it runs such as blastp.

The process reports the name of each step as it begins. It ends with
the result of the last step. A failed step ends it with its name and
error instead. That step raises Failed in the caller. A process that
dies without a word raises it too.

A cancelled job terminates its process.
"""

import asyncio
import multiprocessing
import os
import sys
import traceback
from collections.abc import Callable
from pathlib import Path

from . import common

# Seconds between the checks of a running job.
POLL = 0.1


class Failed(Exception):
    """A step of a job failed. step names it and message says why."""

    def __init__(self, step: str, message: str) -> None:
        super().__init__(step, message)
        self.step = step
        self.message = message

    def __str__(self) -> str:
        return f"{self.step}: {self.message}"


def download(
    bundles: list[str], resources: bool = False, keys: list[str] | None = None
) -> None:
    """Fetch and check the files of bundles. Raise on any mismatch."""
    from . import download as fetching

    manifest = common.load_manifest()
    found = fetching.entries(manifest, bundles, resources, keys)
    if mismatches := fetching.download(manifest, found):
        raise RuntimeError(f"{mismatches} files did not match the manifest")


def members(
    source: str, bundles: list[str] | None = None, human_db: Path | None = None
) -> None:
    """Write the member snapshots of a source."""
    from . import members as snapshots

    snapshots.refresh(common.load_manifest(), source, bundles, human_db)


def build(bundles: list[str]) -> None:
    """Write the lists of bundles into bundles/."""
    from . import build as lists

    manifest = common.load_manifest()
    for bundle in bundles:
        lists.build(bundle, manifest, common.ROOT / "bundles")


def fixture(bundles: list[str]) -> None:
    """Write the fixture rows of bundles to raw/fixture/."""
    from . import fixture as rows

    references = common.load_manifest()["references"]
    for bundle in bundles:
        count = rows.write_part(bundle, references[bundle])
        print(f"{rows.part(bundle)}: {count} genes")


def add(target: str) -> list[str]:
    """Add the unfinished bundles of a taxid or accession. Return them."""
    from . import discover

    return discover.add_target(target)


# A step of a job is its name, its function, and its arguments.
Step = tuple[str, Callable, tuple]


def label(name: str, args: tuple) -> str:
    """Return a step as a log line shows it. Flags and None are left out."""
    words = []
    for arg in args:
        if isinstance(arg, (list, tuple)):
            words += map(str, arg)
        elif arg is not None and not isinstance(arg, bool):
            words.append(str(arg))
    return " ".join([name, *words])


def run(steps: list[Step], log: Path, channel) -> None:
    """Run steps one after another in this process. Report to the parent.

    This is the target of the spawned process. Its stdout and stderr go
    to the log.
    """
    handle = os.open(log, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
    os.dup2(handle, 1)
    os.dup2(handle, 2)
    os.close(handle)
    sys.stdout.reconfigure(line_buffering=True)
    sys.stderr.reconfigure(line_buffering=True)
    result = None
    for name, function, args in steps:
        channel.send(("step", name))
        print("$", label(name, args))
        try:
            result = function(*args)
        # lib raises SystemExit for a few dead ends such as a missing folder.
        except (Exception, SystemExit) as error:
            traceback.print_exc()
            message = f"{type(error).__name__}: {error}".rstrip(": ")
            channel.send(("failed", name, message))
            return
    channel.send(("ok", result))


async def start(steps: list[Step], log: Path, on_step: Callable[[str], None]):
    """Run the steps of a job in a spawned process. Return the last result.

    on_step gets the name of each step as it begins. Raise Failed when a
    step fails or the process dies.
    """
    context = multiprocessing.get_context("spawn")
    receiver, sender = context.Pipe(duplex=False)
    process = context.Process(target=run, args=(steps, log, sender), daemon=True)
    process.start()
    sender.close()
    step = steps[0][0] if steps else ""
    try:
        while True:
            # poll is also true at the end of the pipe. recv then raises.
            ended = False
            while not ended and receiver.poll():
                try:
                    message = receiver.recv()
                except EOFError:
                    ended = True
                    continue
                if message[0] == "step":
                    step = message[1]
                    on_step(step)
                elif message[0] == "failed":
                    raise Failed(message[1], message[2])
                else:
                    return message[1]
            if ended or not process.is_alive():
                process.join()
                raise Failed(step, f"the job process died with code {process.exitcode}")
            await asyncio.sleep(POLL)
    except asyncio.CancelledError:
        process.terminate()
        raise
    finally:
        # A second cancel must not leave the process running.
        while process.is_alive():
            try:
                await asyncio.to_thread(process.join, 1)
            except asyncio.CancelledError:
                process.terminate()
        receiver.close()


def call(steps: list[Step], log: Path):
    """Run the steps of a job in a spawned process and wait for it."""
    return asyncio.run(start(steps, log, lambda name: None))
