# SPDX-License-Identifier: GPL-3.0-or-later
import asyncio

import pytest

import fake_steps
from lib import jobs


def test_label():
    assert jobs.label("download", (["G/A"], False, None)) == "download G/A"
    assert jobs.label("members", ("blast", ["G/A"], "db")) == "members blast G/A db"


def test_call_returns_the_last_result(tmp_path):
    log = tmp_path / "job.log"
    steps = [("hello", fake_steps.hello, ("x",)), ("hello", fake_steps.hello, ("y",))]
    assert jobs.call(steps, log) == ["y", "done"]
    text = log.read_text()
    # The log takes the output of programs the step runs too.
    assert text.index("$ hello x") < text.index("hello y")
    assert "from a child program" in text


def test_failed_step_names_itself(tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_CALLS", str(tmp_path / "calls.txt"))
    monkeypatch.setenv("FAKE_FAIL", '{"build": ["G/A"]}')
    log = tmp_path / "job.log"
    seen = []
    steps = [
        ("fixture", fake_steps.fixture, (["G/A"],)),
        ("build", fake_steps.build, (["G/A"],)),
        ("fixture", fake_steps.fixture, (["G/B"],)),
    ]
    with pytest.raises(jobs.Failed) as caught:
        asyncio.run(jobs.start(steps, log, seen.append))
    assert (caught.value.step, caught.value.message) == ("build", "RuntimeError: boom")
    assert seen == ["fixture", "build"]
    assert "Traceback" in log.read_text()
    assert (tmp_path / "calls.txt").read_text() == "fixture G/A\nbuild G/A\n"


def test_dead_process_fails(tmp_path):
    with pytest.raises(jobs.Failed) as caught:
        jobs.call([("die", fake_steps.die, ())], tmp_path / "job.log")
    assert caught.value.step == "die"
    assert "died with code 3" in caught.value.message
