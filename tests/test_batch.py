# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import json
import os

import pytest

import batch
import fake_steps
from lib import common

SURVEY = (
    "species_taxid\tname\tclade\tensembl\trapid_release\trefseq"
    "\trefseq_annotated\trefseq_reference\n"
    "9606\tHomo sapiens\tmammals\t1\t0\t1\t1\tGCF_1.1\n"
    "7227\tDrosophila melanogaster\tinvertebrates\t1\t0\t1\t1\tGCF_2.1\n"
    "7460\tApis mellifera\tinvertebrates\t0\t1\t0\t0\t\n"
    "10090\tMus musculus\tmammals\t1\t0\t1\t1\tGCF_3.1\n"
)


def test_select(tmp_path):
    path = tmp_path / "species.tsv"
    path.write_text(SURVEY)
    taxa = [species.taxid for species in batch.select(path, [], None)]
    assert taxa == ["9606", "7227", "10090"]
    taxa = [species.taxid for species in batch.select(path, ["mammals"], 1)]
    assert taxa == ["9606"]


def test_status(tmp_path):
    path = tmp_path / "status.tsv"
    assert batch.read_status(path) == {}
    human = batch.Species("9606", "Homo sapiens", "mammals")
    batch.write_status(path, human, "failed", 12.3, [])
    batch.write_status(path, human, "ok", 45.6, ["A", "B"])
    batch.write_status(path, batch.Species("7227"), "failed", 1, [])
    assert batch.read_status(path) == {"9606": "ok", "7227": "failed"}
    assert path.read_text().splitlines()[2].split("\t")[:6] == [
        "9606",
        "Homo sapiens",
        "mammals",
        "ok",
        "46",
        "A B",
    ]
    path = tmp_path / "bundles.tsv"
    batch.write_bundle(path, "G/A", "", "failed", "download", 3)
    batch.write_bundle(path, "G/A", "9606", "ok", "build", 9.6)
    assert batch.read_status(path, "bundle") == {"G/A": "ok"}
    assert path.read_text().splitlines()[2].split("\t")[:5] == [
        "G/A",
        "9606",
        "ok",
        "build",
        "10",
    ]


def test_read_bundles(tmp_path):
    path = tmp_path / "todo.txt"
    path.write_text("G/A\n\n  G/B \n")
    assert batch.read_bundles(path) == ["G/A", "G/B"]


def test_last_line(tmp_path):
    path = tmp_path / "x.log"
    assert batch.last_line(path) == ""
    path.write_text("$ download G/A\nfetched raw/y\n\n")
    assert batch.last_line(path) == "fetched raw/y"


def manifest(root, bundles):
    """Write a manifest with a resource, a human reference, and bundles.

    bundles maps each bundle of G/ to its member source and file names.
    """
    common.yaml().dump(
        {"resources": {"r": {"url": "https://x/shared.gz"}}, "blast": {"human": "G/H"}},
        root / "references.yaml",
    )
    (root / "references" / "G").mkdir(parents=True, exist_ok=True)
    for bundle, (source, names, *bridge) in bundles.items():
        files = {name: {"url": f"https://x/{name}"} for name in names}
        ref = {"members": source, "files": files}
        if bridge:
            ref["xref_bridge"] = bridge[0]
        common.yaml().dump(ref, root / "references" / "G" / f"{bundle}.yaml")


def test_prune(root):
    manifest(
        root,
        {
            "H": ("hgnc", ["human.gz"]),
            "A": ("blast", ["a.gz", "shared.gz", "human.gz", "twin.gz"]),
            "B": ("blast", ["b.gz"]),
            "E": ("blast", ["e.gz"], "G/T"),
            "T": ("blast", ["twin.gz"]),
        },
    )
    (root / "references" / "G" / "C.yaml").write_text("not: [valid")
    for name in ("a.gz", "shared.gz", "human.gz", "b.gz", "twin.gz"):
        (root / "raw" / name).write_bytes(b"x" * 10)
    # E is in flight. Its bridge T keeps twin.gz.
    assert batch.prune(["G/A"], ["G/E"]) == 10
    assert sorted(path.name for path in (root / "raw").iterdir()) == [
        "b.gz",
        "human.gz",
        "shared.gz",
        "twin.gz",
    ]
    assert batch.prune(["G/T"]) == 10
    assert batch.prune([]) == 0


def test_progress(monkeypatch):
    now = [100.0]
    monkeypatch.setattr(batch.time, "monotonic", lambda: now[0])
    progress = batch.Progress(10, "bundles")
    assert progress.line("2 computing") == "0/10 bundles done, 0 failed, 2 computing"
    now[0] = 160.0
    progress.end(True)
    progress.end(False)
    assert progress.line("x") == "2/10 bundles done, 1 failed, x, about 4m00s left"


def fake(root, monkeypatch, fail):
    """Run fake steps that log to calls.txt. fail maps a step to its bad words.

    Return the calls file and the list that counts human database builds.
    """
    calls = root / "calls.txt"
    monkeypatch.setenv("FAKE_CALLS", str(calls))
    monkeypatch.setenv("FAKE_FAIL", json.dumps(fail))
    monkeypatch.setattr(batch, "POLL", 0.05)
    built = []
    monkeypatch.setattr(
        batch.members, "shared_human", lambda directory, manifest: built.append(1)
    )
    return calls, built


def pipeline_of(args, root, species, bundles, **steps):
    pipeline = batch.Pipeline(args, root / "raw" / "batch", species, bundles)
    pipeline.steps = {**fake_steps.STEPS, **steps}
    return pipeline


def options(**changes):
    values = dict(
        compute=2,
        downloads=2,
        keep_raw=False,
        every=0,
        skip_failed=False,
        fixture_only=False,
    )
    return argparse.Namespace(**{**values, **changes})


def test_run_bundles(root, monkeypatch, capsys):
    manifest(
        root,
        {
            "H": ("hgnc", ["human.gz"]),
            "A": ("blast", ["a.gz"]),
            "B": ("blast", ["b.gz"]),
            "C": (None, ["c.gz"]),
            "D": ("blast", ["d.gz"]),
            "M": ("mgi", ["m.gz"]),
            "N": ("mgi", ["n.gz"]),
        },
    )
    for name in ("a.gz", "b.gz", "c.gz", "d.gz", "human.gz"):
        (root / "raw" / name).write_bytes(b"x" * 10)
    calls_file, built = fake(root, monkeypatch, {"download": ["G/B"], "build": ["G/D"]})
    queue = ["G/A", "G/B", "G/C", "G/D", "G/M", "G/N"]
    pipeline = pipeline_of(options(), root, [], queue)
    progress = pipeline.run()
    assert (progress.ok, progress.failed) == (4, 2)
    status = batch.read_status(pipeline.bundle_status, "bundle")
    assert status == {
        "G/A": "ok",
        "G/B": "failed",
        "G/C": "ok",
        "G/D": "failed",
        "G/M": "ok",
        "G/N": "ok",
    }
    rows = [
        line.split("\t") for line in pipeline.bundle_status.read_text().splitlines()
    ]
    steps = {row[0]: row[3] for row in rows[1:]}
    assert steps["G/B"] == "download" and steps["G/D"] == "build"
    # The human database is built once for every blast bundle.
    assert built == [1]
    calls = calls_file.read_text().splitlines()
    human_db = str(root / "raw" / "batch" / "human-db")
    assert f"members blast G/A {human_db}" in calls
    assert "members mgi" in calls
    assert not any(call.startswith("members") and "G/C" in call for call in calls)
    assert "build G/C" in calls
    # The fixture rows come last. The files are still in raw/ then.
    assert calls.index("fixture G/A") > calls.index("build G/A")
    assert "fixture G/D" not in calls
    # A failed download never reaches the compute pool.
    assert not any("G/B" in call for call in calls if not call.startswith("download"))
    # Built bundles lose their files. Failed ones keep them.
    left = sorted(path.name for path in (root / "raw").iterdir() if path.is_file())
    assert left == ["b.gz", "d.gz", "human.gz"]
    log = (root / "raw" / "batch" / "logs" / "G" / "A.log").read_text()
    assert log.index("$ download G/A") < log.index("$ members blast G/A")
    assert log.index("$ members blast") < log.index("$ build G/A")
    # A failed step leaves its traceback in the log.
    log = (root / "raw" / "batch" / "logs" / "G" / "D.log").read_text()
    assert "Traceback" in log and "RuntimeError: boom" in log
    err = capsys.readouterr().err
    assert "compute G/A" in err
    assert "done G/A in" in err and "freed 0 MB" in err
    assert "FAILED G/B in download after" in err
    assert "FAILED G/D in build after" in err and "RuntimeError: boom" in err
    assert "6/6 bundles done, 2 failed" in err
    assert "raw/ holds" in err


def test_run_holds_a_source(root, monkeypatch):
    """Two bundles of one snapshot source never compute at once."""
    manifest(
        root,
        {"H": ("hgnc", []), "M": ("mgi", []), "N": ("mgi", []), "A": ("blast", [])},
    )
    fake(root, monkeypatch, {})
    pipeline = pipeline_of(options(compute=3), root, [], ["G/M", "G/N", "G/A"])
    most = []
    run_job = pipeline.run_job

    async def watch(kind, name, steps, fresh):
        computing = [job.name for job in pipeline.running if job.kind == "compute"]
        if kind == "compute":
            most.append(sum(one in ("G/M", "G/N") for one in [*computing, name]))
        return await run_job(kind, name, steps, fresh)

    monkeypatch.setattr(pipeline, "run_job", watch)
    assert pipeline.run().ok == 3
    assert max(most) == 1


def test_run_species(root, monkeypatch, capsys):
    manifest(root, {"H": ("hgnc", []), "A": ("blast", []), "C": (None, [])})
    calls_file, _ = fake(root, monkeypatch, {"build": ["G/C"]})
    species = [batch.Species(taxid) for taxid in ("1", "2", "3")]
    pipeline = pipeline_of(options(keep_raw=True), root, species, [])
    progress = pipeline.run()
    assert (progress.ok, progress.failed) == (1, 2)
    assert batch.read_status(pipeline.species_status) == {
        "1": "failed",
        "2": "failed",
        "3": "ok",
    }
    rows = [
        line.split("\t") for line in pipeline.species_status.read_text().splitlines()
    ]
    assert rows[1][0] == "2" and rows[1][5] == ""
    assert [row[5] for row in rows[1:] if row[0] == "1"] == ["G/A"]
    rows = [
        line.split("\t") for line in pipeline.bundle_status.read_text().splitlines()
    ]
    assert {row[0]: row[1:3] for row in rows[1:]} == {
        "G/A": ["1", "ok"],
        "G/C": ["1", "failed"],
    }
    calls = calls_file.read_text().splitlines()
    assert "download G/A" in calls and "download G/C" in calls
    err = capsys.readouterr().err
    assert "add 1\n" in err
    assert "added 1, 2 bundles to build" in err
    assert "FAILED to add 2." in err and "no assembly for taxon 2" in err
    assert "done 3 in" in err
    assert "FAILED 1 in" in err and "1 bundles built" in err
    assert "3/3 species done, 2 failed" in err
    assert "1 bundles built, 1 failed" in err


def test_downloads_do_not_wait_on_compute(root, monkeypatch):
    manifest(root, {"H": ("hgnc", []), **{b: ("blast", []) for b in "ABCDE"}})
    fake(root, monkeypatch, {})
    queue = [f"G/{b}" for b in "ABCDE"]
    pipeline = pipeline_of(options(compute=1), root, [], queue)
    most = []
    run_job = pipeline.run_job

    async def watch(kind, name, steps, fresh):
        most.append(pipeline.ready.qsize() + pipeline.kinds()["download"])
        return await run_job(kind, name, steps, fresh)

    monkeypatch.setattr(pipeline, "run_job", watch)
    assert pipeline.run().ok == 5
    assert max(most) > 1


def test_interrupt(root, monkeypatch):
    manifest(root, {"H": ("hgnc", []), "A": ("blast", [])})
    calls_file, _ = fake(root, monkeypatch, {})
    pipeline = pipeline_of(
        options(every=0), root, [], ["G/A"], download=fake_steps.slow
    )

    def stop():
        # Wait until the job process has started its step.
        if "pid" not in (calls_file.read_text() if calls_file.exists() else ""):
            return
        raise KeyboardInterrupt

    monkeypatch.setattr(pipeline, "report", stop)
    with pytest.raises(KeyboardInterrupt):
        pipeline.run()
    assert not pipeline.running
    assert not pipeline.bundle_status.exists()
    pid = int(calls_file.read_text().split()[1])
    with pytest.raises(ProcessLookupError):
        os.kill(pid, 0)


def test_run_fixture_only(root, monkeypatch):
    manifest(root, {"H": ("hgnc", []), "A": ("blast", []), "M": ("mgi", [])})
    # A has its annotation in raw/ already. Its proteins do not count.
    files = {
        "annotation": {"url": "https://x/a.gff.gz"},
        "proteins": {"url": "https://x/a.faa.gz"},
    }
    common.yaml().dump(
        {"members": "blast", "files": files}, root / "references" / "G" / "A.yaml"
    )
    (root / "raw" / "a.gff.gz").write_bytes(b"x")
    calls_file, built = fake(root, monkeypatch, {})
    args = options(fixture_only=True)
    pipeline = pipeline_of(args, root, [], ["G/A", "G/M"])
    assert list(pipeline.ready) == ["G/A"] and pipeline.queued() == ["G/M"]
    assert pipeline.run().ok == 2
    calls = sorted(calls_file.read_text().splitlines())
    assert calls == [
        "download G/A annotation",
        "download G/M annotation",
        "fixture G/A",
        "fixture G/M",
    ]
    # G/A checks its annotation in its compute job.
    log = (root / "raw" / "batch" / "logs" / "G" / "A.log").read_text()
    assert log.index("$ download G/A annotation") < log.index("$ fixture G/A")
    assert built == []
    assert pipeline.bundle_status.name == "fixture.tsv"
    assert batch.read_status(pipeline.bundle_status, "bundle") == {
        "G/A": "ok",
        "G/M": "ok",
    }


def test_merge_fixture(root, monkeypatch):
    monkeypatch.setattr(batch.fixture, "PARTS", root / "raw" / "fixture")
    merged = []
    monkeypatch.setattr(batch.fixture, "merge", lambda out: merged.append(out) or 0)
    batch.merge_fixture()
    assert merged == []
    (root / "raw" / "fixture" / "G").mkdir(parents=True)
    (root / "raw" / "fixture" / "G" / "A.tsv").write_text("bundle\n")
    batch.merge_fixture()
    assert merged == [root / "fixture" / "genomes.tsv"]


def test_prune_keeps_the_search_references(root):
    manifest(
        root,
        {
            "H": ("hgnc", ["human.gz"]),
            "R": ("sgd", ["yeast.gz"]),
            "A": ("blast", ["a.gz", "yeast.gz"]),
        },
    )
    top = common.yaml().load(root / "references.yaml")
    top["blast"]["references"] = [{"clade": 4751, "bundle": "G/R"}]
    common.yaml().dump(top, root / "references.yaml")
    assert batch.search_bundles(common.load_manifest()) == ["G/H", "G/R"]
    for name in ("a.gz", "yeast.gz"):
        (root / "raw" / name).write_bytes(b"x" * 10)
    assert batch.prune(["G/A"]) == 10
    assert [path.name for path in (root / "raw").iterdir()] == ["yeast.gz"]
