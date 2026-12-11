# SPDX-License-Identifier: GPL-3.0-or-later
import update
from lib import discover


def test_pending_takes_mito_records(root, monkeypatch):
    report = {
        "accession": "GCF_1.1",
        "paired_accession": None,
        "organism": {"tax_id": 9365},
        "annotation_info": {"name": "GCF_1.1-RS_2026_01"},
    }
    monkeypatch.setattr(discover, "annotations", lambda taxid: [report])
    monkeypatch.setattr(discover, "ensembl_bundle", lambda report: None)
    monkeypatch.setattr(
        discover.add, "mito_records", lambda taxid: ["NC_1.1", "NC_2.1"]
    )
    (root / "bundles" / "NC_1.1" / "RefSeq").mkdir(parents=True)
    manifest = {"references": {"NC_1.1/RefSeq": {}}}
    assert discover.pending("9365", manifest) == {
        "GCF_1.1": ["GCF_1.1/RefSeq-RS_2026_01"],
        "NC_2.1": ["NC_2.1/RefSeq"],
    }


def test_add_target(root, monkeypatch, capsys):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references" / "G").mkdir(parents=True)
    wanted = {"GCF_1.1": ["G/A", "G/B"]}
    monkeypatch.setattr(discover, "pending", lambda target, manifest: wanted)
    monkeypatch.setattr(
        discover.add, "new_entries", lambda manifest, accessions: accessions
    )
    saved = []

    def save(found):
        saved.append(found)
        (root / "references" / "G" / "A.yaml").write_text("files: {}\n")

    monkeypatch.setattr(discover.add, "save", save)
    # G/B could not be placed. Only G/A is in references/.
    assert discover.add_target("9606") == ["G/A"]
    assert saved == [["GCF_1.1"]]
    monkeypatch.setattr(discover, "pending", lambda target, manifest: {})
    assert discover.add_target("9606") == []
    assert capsys.readouterr().out == "Nothing to add.\n"


def test_run_writes_the_fixture(root, monkeypatch, capsys):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references" / "G").mkdir(parents=True)
    ran = []

    def add(target):
        (root / "references" / "G" / "A.yaml").write_text("files: {}\nmembers: hgnc\n")
        return ["G/A"]

    def record(name):
        return lambda *args: ran.append(update.jobs.label(name, args))

    monkeypatch.setattr(update.jobs, "add", add)
    for name in ("download", "members", "build", "fixture"):
        monkeypatch.setattr(update.jobs, name, record(name))
    monkeypatch.setattr(update, "merge", lambda out: ran.append("merge") or 0)
    monkeypatch.setattr(update.check, "check", lambda manifest, bundles: [])
    monkeypatch.setattr("sys.argv", ["update.py", "9606"])
    update.main()
    assert ran == [
        "download G/A",
        "members hgnc",
        "build G/A",
        "fixture G/A",
        "merge",
    ]
    out = capsys.readouterr().out.splitlines()
    assert out[0] == "$ add 9606" and "$ build G/A" in out
    assert "fixture/genomes.tsv" in out[-1]
