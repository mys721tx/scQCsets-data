# SPDX-License-Identifier: GPL-3.0-or-later
import subprocess

import aligners
import members
import pytest


def test_aligner(tmp_path):
    assert type(aligners.aligner("blast", tmp_path)) is members.Blast
    assert aligners.aligner("diamond:sensitive", tmp_path).mode == "sensitive"
    assert aligners.aligner("mmseqs:7.5", tmp_path).sensitivity == "7.5"
    for spec in ("diamond", "mmseqs", "blast:x", "hmmer:1"):
        with pytest.raises(ValueError):
            aligners.aligner(spec, tmp_path)


def test_compare():
    assert aligners.compare({"a", "b", "c"}, {"b", "c", "d", "e"}) == [3, 2, 2, 1]


class Recorder:
    """Record the commands of subprocess.run and answer with fixed output."""

    def __init__(self, stdout="", write=None):
        self.calls, self.stdout, self.write = [], stdout, write

    def __call__(self, command, **kwargs):
        command = [str(part) for part in command]
        self.calls.append(command)
        if self.write:
            self.write(command)
        return subprocess.CompletedProcess(command, 0, self.stdout, "")


def test_diamond(tmp_path, monkeypatch):
    run = Recorder("Q\tS\t50\t100\t1e-20\t120\n")
    monkeypatch.setattr(subprocess, "run", run)
    monkeypatch.setenv("THREADS", "8")
    diamond = aligners.Diamond(tmp_path, "very-sensitive")
    database = diamond.database("target", {"S": "MKV"})
    assert (tmp_path / "target.fa").read_text() == ">S\nMKV\n"
    hits = list(diamond.search(tmp_path / "q.fa", database))
    assert hits == [["Q", "S", "50", "100", "1e-20", "120"]]
    makedb, blastp = run.calls
    assert makedb[:3] == ["diamond", "makedb", "--quiet"]
    assert "--very-sensitive" in blastp
    assert blastp[blastp.index("--threads") + 1] == "8"
    assert blastp[-6:] == ["qseqid", "sseqid", "pident", "length", "evalue"] + [
        "bitscore"
    ]
    list(aligners.Diamond(tmp_path, "default").search(tmp_path / "q.fa", database))
    assert not any(part.endswith("sensitive") for part in run.calls[-1])


def test_mmseqs(tmp_path, monkeypatch):
    def write(command):
        if "easy-search" in command:
            (tmp_path / "hits.m8").write_text("Q\tS\t50\t100\t1e-20\t120\n")

    run = Recorder(write=write)
    monkeypatch.setattr(subprocess, "run", run)
    mmseqs = aligners.MMseqs(tmp_path, "7.5")
    database = mmseqs.database("target", {"S": "MKV"})
    assert database == tmp_path / "target.mmseqs"
    hits = list(mmseqs.search(tmp_path / "q.fa", database))
    assert hits == [["Q", "S", "50", "100", "1e-20", "120"]]
    assert not (tmp_path / "hits.m8").exists()
    search = run.calls[-1]
    assert search[search.index("-s") + 1] == "7.5"
    assert search[-1] == aligners.MMseqs.FIELDS


class FakeAligner:
    """Answer searches from a table keyed by query name and database name."""

    def __init__(self, hits):
        self.hits = hits

    def fasta(self, name, proteins, ids=None):
        return name

    def database(self, name, proteins):
        return name

    def search(self, query, database, targets="50", dbsize=None):
        return [hit.split() for hit in self.hits.get((query, database), [])]


def test_run(root, monkeypatch):
    human_list = root / "bundles" / "HUMAN" / "ribosomal.tsv"
    human_list.parent.mkdir(parents=True)
    human_list.write_text("gene_id\tName\nH1\tRPSA\n")
    monkeypatch.setattr(members, "ROOT", root)
    hits = {
        ("members", "target"): ["H1 T1 0 0 0 90", "H1 T2 0 0 0 90"],
        ("candidates", "human"): ["T1 H1 50 100 1e-20 120", "T2 H2 50 100 1e-20 99"],
    }
    monkeypatch.setattr(aligners, "aligner", lambda spec, work: FakeAligner(hits))
    manifest = {
        "blast": {"human": "HUMAN"},
        "resources": {},
        "references": {"B": {"categories": ["ribosomal", "hemoglobin"]}},
    }
    loaded = {"human": {}, "B": ({}, {"T1": "G1", "T2": "G2"})}
    results = list(aligners.run("blast", manifest, ["B"], root, loaded))
    assert [(bundle, category, kept) for bundle, category, _, kept in results] == [
        ("", "shared databases", set()),
        ("B", "ribosomal", {"G1"}),
    ]
