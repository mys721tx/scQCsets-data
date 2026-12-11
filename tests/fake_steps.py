# SPDX-License-Identifier: GPL-3.0-or-later
"""Fake job steps for the batch and jobs tests.

The job processes import this module. Each step appends its log label to
the file that FAKE_CALLS names. FAKE_FAIL is a JSON
map of step names to words. A step whose words meet it raises.
"""

import json
import os
import time

from lib.jobs import label


def record(name: str, args: tuple) -> None:
    line = label(name, args)
    with open(os.environ["FAKE_CALLS"], "a", encoding="utf-8") as handle:
        handle.write(line + "\n")
    print("working on", line, flush=True)
    time.sleep(0.2)
    fail = json.loads(os.environ.get("FAKE_FAIL", "{}"))
    if any(word in fail.get(name, ()) for word in line.split()[1:]):
        print("boom", flush=True)
        raise RuntimeError("boom")


def download(bundles, resources=False, keys=None):
    record("download", (bundles, resources, keys))


def members(source, bundles=None, human_db=None):
    record("members", (source, bundles, human_db))


def build(bundles):
    record("build", (bundles,))


def fixture(bundles):
    record("fixture", (bundles,))


def add(target):
    record("add", (target,))
    if target == "2":
        raise RuntimeError("no assembly for taxon 2")
    return {"1": ["G/A", "G/C"], "3": []}[target]


def slow(*args):
    """Write this process's ID and wait a minute."""
    with open(os.environ["FAKE_CALLS"], "a", encoding="utf-8") as handle:
        handle.write(f"pid {os.getpid()}\n")
    time.sleep(60)


def die():
    os._exit(3)


def hello(name):
    import subprocess

    print("hello", name, flush=True)
    subprocess.run(["echo", "from a child program"], check=True)
    return [name, "done"]


STEPS = {
    "add": add,
    "download": download,
    "members": members,
    "build": build,
    "fixture": fixture,
}
