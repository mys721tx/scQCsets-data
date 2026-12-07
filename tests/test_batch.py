# SPDX-License-Identifier: GPL-3.0-or-later
import argparse

import batch
import common
import pytest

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


def test_step(tmp_path):
    path = tmp_path / "x.log"
    assert batch.step(path) == ("update.py", "")
    path.write_text(
        "$ /a/scripts/add.py GCF_1\nwrote x\n"
        "$ /a/scripts/download.py --resources B\nfetched raw/y\n\n"
    )
    assert batch.step(path) == ("download.py", "fetched raw/y")
    path.write_text(
        "x\nCommit: references/G/B1.yaml references/G/B2.yaml bundles/G/B1\n"
    )
    assert batch.bundles_of(path) == ["G/B1", "G/B2"]
    assert batch.bundles_of(tmp_path / "missing.log") == []


def test_prune(root):
    common.yaml().dump(
        {"resources": {"r": {"url": "https://x/shared.gz"}}, "blast": {"human": "G/H"}},
        root / "references.yaml",
    )
    (root / "references" / "G").mkdir(parents=True)
    for bundle, names in {
        "H": ["human.gz"],
        "A": ["a.gz", "shared.gz", "human.gz"],
        "B": ["b.gz"],
    }.items():
        files = {name: {"url": f"https://x/{name}"} for name in names}
        path = root / "references" / "G" / f"{bundle}.yaml"
        common.yaml().dump({"files": files}, path)
    (root / "references" / "G" / "C.yaml").write_text("not: [valid")
    for name in ("a.gz", "shared.gz", "human.gz", "b.gz"):
        (root / "raw" / name).write_bytes(b"x" * 10)
    assert batch.prune(["G/A"]) == 10
    assert sorted(path.name for path in (root / "raw").iterdir()) == [
        "b.gz",
        "human.gz",
        "shared.gz",
    ]
    assert batch.prune([]) == 0


def test_progress(monkeypatch):
    now = [100.0]
    monkeypatch.setattr(batch.time, "monotonic", lambda: now[0])
    progress = batch.Progress(10, 2)
    assert progress.line(2) == "0/10 done, 0 failed, 2 running"
    now[0] = 160.0
    progress.end(True, 60)
    progress.end(False, 60)
    assert progress.line(2) == "2/10 done, 1 failed, 2 running, about 4m00s left"


UPDATE = """import sys, time
taxid = sys.argv[1]
print("$ scripts/download.py --resources B" + taxid, flush=True)
time.sleep(1.5)
if taxid == "2":
    sys.exit(1)
print("Commit: references/B" + taxid + ".yaml bundles/B" + taxid)
"""


def test_run(tmp_path, monkeypatch, capsys):
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    (scripts / "update.py").write_text(UPDATE)
    monkeypatch.setattr(batch, "SCRIPTS", scripts)
    monkeypatch.setattr(batch.common, "RAW", tmp_path)
    args = argparse.Namespace(jobs=2, keep_raw=True, every=0)
    queue = [batch.Species(taxid) for taxid in ("1", "2", "3")]
    progress = batch.run(queue, args, tmp_path / "batch")
    assert (progress.ok, progress.failed) == (2, 1)
    status = batch.read_status(tmp_path / "batch" / "status.tsv")
    assert status == {"1": "ok", "2": "failed", "3": "ok"}
    err = capsys.readouterr().err
    assert "start 1\n" in err
    assert "done 1 in" in err and "1 bundles" in err
    assert "FAILED 2 in" in err
    assert "in download.py: $ scripts/download.py" in err
    assert "3/3 done, 1 failed, 0 running" in err
    assert "GB" in err.split("running, raw/ holds ")[1]


def test_interrupt(tmp_path, monkeypatch):
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    (scripts / "update.py").write_text("import time\ntime.sleep(60)\n")
    monkeypatch.setattr(batch, "SCRIPTS", scripts)

    def stop(seconds):
        raise KeyboardInterrupt

    monkeypatch.setattr(batch.time, "sleep", stop)
    args = argparse.Namespace(jobs=1, keep_raw=True, every=60)
    with pytest.raises(KeyboardInterrupt):
        batch.run([batch.Species("1")], args, tmp_path / "batch")
    assert not (tmp_path / "batch" / "status.tsv").exists()
