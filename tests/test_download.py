# SPDX-License-Identifier: GPL-3.0-or-later
import hashlib

import pytest

from lib import download


def test_digest(tmp_path):
    path = tmp_path / "x"
    path.write_bytes(b"abc")
    assert download.digest(path, "md5") == "900150983cd24fb0d6963f7d28e17f72"


def test_drop_keys(tmp_path):
    path = tmp_path / "a.json"
    path.write_text('{"responseHeader": {"QTime": 3}, "response": {"docs": ["é"]}}')
    download.drop_keys(path, ["responseHeader"])
    assert path.read_text(encoding="utf-8") == '{"response":{"docs":["é"]}}\n'


MANIFEST = {
    "resources": {"r": {"url": "https://h/r.txt"}},
    "references": {
        "G/A": {
            "files": {
                "annotation": {"url": "https://h/a.gff"},
                "proteins": {"url": "https://h/a.faa"},
            }
        },
        "G/B": {"files": {"annotation": {"url": "https://h/b.gff"}}},
    },
}


def urls(found):
    return [(bundle, entry["url"].rsplit("/", 1)[1]) for bundle, entry in found]


def test_entries():
    every = [(None, "r.txt"), ("G/A", "a.gff"), ("G/A", "a.faa"), ("G/B", "b.gff")]
    assert urls(download.entries(MANIFEST)) == every
    assert urls(download.entries(MANIFEST, resources=True)) == [(None, "r.txt")]
    assert urls(download.entries(MANIFEST, ["G/A"], keys=["annotation"])) == [
        ("G/A", "a.gff")
    ]
    assert urls(download.entries(MANIFEST, ["G/B"], resources=True)) == [
        (None, "r.txt"),
        ("G/B", "b.gff"),
    ]


@pytest.fixture
def served(root, monkeypatch):
    """Serve each URL as its last path part in bytes."""

    def fetch(url, path, accept=None):
        path.write_bytes(url.rsplit("/", 1)[1].encode())

    monkeypatch.setattr(download, "fetch", fetch)
    monkeypatch.setattr(download, "RAW", root / "raw")
    monkeypatch.setattr(download, "local_path", lambda e: root / "raw" / e["file"])
    return root


def sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def test_fetch_entry_outcomes(served):
    new = {"url": "https://h/x", "file": "x"}
    assert download.fetch_entry(new) == "new"
    assert new["sha256"] == sha("x") and new["retrieved"]
    assert download.fetch_entry(new) == "ok"
    (served / "raw" / "x").write_text("changed")
    assert download.fetch_entry(new) == "fetched"
    bad = {"url": "https://h/y", "file": "y", "sha256": sha("other")}
    assert download.fetch_entry(bad) == "mismatch"
    assert not list((served / "raw").glob("y*"))


def test_download_counts_mismatches(served, monkeypatch, capsys):
    saved = []
    monkeypatch.setattr(download, "save_manifest", lambda *a, **k: saved.append(a))
    found = [
        ("G/A", {"url": "https://h/x", "file": "x"}),
        ("G/A", {"url": "https://h/y", "file": "y", "sha256": sha("other")}),
    ]
    assert download.download({}, found) == 1
    out, err = capsys.readouterr()
    assert out.startswith("new       ") and "MISMATCH  " in err
    assert saved == [({}, ["G/A"])]
