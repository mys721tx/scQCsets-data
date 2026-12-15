# SPDX-License-Identifier: GPL-3.0-or-later
import gzip

from lib import accuracy, members


def test_replay_answers_the_proteins_asked_for():
    replay = accuracy.Replay(
        {
            "candidates": [["T1", "H1"], ["T2", "H1"]],
            ("kept", "cyanobacterium"): [["T1", "C1"]],
        }
    )
    query = replay.fasta("candidates", {}, {"T2"})
    assert replay.search(query, "reference") == [["T2", "H1"]]
    query = replay.fasta("kept", {}, {"T1", "T2"})
    assert replay.search(query, "cyanobacterium") == [["T1", "C1"]]
    assert replay.search(replay.fasta("rivals", {}), "reference") == []


def test_replay_gives_reciprocal_the_same_rows_as_blast():
    hits = {
        "members": [["H1", "T1", "0", "0", "0", "598"]],
        "candidates": [
            "T1 H1 97 295 1e-180 598 1 295 1 295".split(),
            "T1 H2 97 295 1e-180 598 1 295 1 295".split(),
            "T9 H1 97 295 1e-180 598 1 295 1 295".split(),
        ],
        "rivals": ["H1 H2 97 295 1e-180 595 1 295 1 295".split()],
    }
    human = {"H1": "M" * 295, "H2": "M" * 295}
    target = {"T1": accuracy.Length(295)}
    rows = members.reciprocal(
        accuracy.Replay(hits), {"H1": "RPSA"}, human, "H", target, "T"
    )
    assert [row[0] for row in rows] == ["T1"]


def test_length_stands_in_for_a_sequence():
    assert len(accuracy.Length(348)) == 348


def test_hits_round_trip(tmp_path):
    path = tmp_path / "hits.tsv.gz"
    accuracy.write_hits(path, [["a", "b"], ["c", "d"]])
    assert accuracy.read_hits(path) == [["a", "b"], ["c", "d"]]
    assert gzip.open(path, "rt").read() == "a\tb\nc\td\n"
    assert accuracy.read_hits(tmp_path / "missing.tsv.gz") == []


def test_benchmark_of():
    assert accuracy.benchmark_of({"members": "mgi"}) == "loo"
    assert accuracy.benchmark_of({"members": "blast", "taxid": 9823}) == "vgnc"
    assert accuracy.benchmark_of({"members": "blast", "taxid": 9371}) == "impact"


def test_score_sentinels(monkeypatch):
    panel = [
        ["B", "ribosomal", "g1", "kept", "a true ortholog"],
        ["B", "ribosomal", "g2", "dropped", "a chimera"],
        ["C", "ribosomal", "g3", "kept", "another bundle"],
    ]
    monkeypatch.setattr(accuracy, "sentinels", lambda: panel)
    monkeypatch.setattr(accuracy, "VARIANTS", {"member": None, "oma": None})
    found = {
        ("ribosomal", "member"): [("g1",), ("g2",)],
        ("ribosomal", "oma"): [("g1",)],
    }
    rows = accuracy.score_sentinels("B", found)
    assert [(row[2], row[5], row[6], row[7]) for row in rows] == [
        ("g1", "member", "kept", "true"),
        ("g1", "oma", "kept", "true"),
        ("g2", "member", "kept", "false"),
        ("g2", "oma", "dropped", "true"),
    ]
