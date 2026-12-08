# SPDX-License-Identifier: GPL-3.0-or-later
import update


def test_pending_takes_mito_records(root, monkeypatch):
    report = {
        "accession": "GCF_1.1",
        "paired_accession": None,
        "organism": {"tax_id": 9365},
        "annotation_info": {"name": "GCF_1.1-RS_2026_01"},
    }
    monkeypatch.setattr(update.discover, "annotations", lambda taxid: [report])
    monkeypatch.setattr(update.discover, "ensembl_bundle", lambda report: None)
    monkeypatch.setattr(
        update.discover.add, "mito_records", lambda taxid: ["NC_1.1", "NC_2.1"]
    )
    (root / "bundles" / "NC_1.1" / "RefSeq").mkdir(parents=True)
    manifest = {"references": {"NC_1.1/RefSeq": {}}}
    assert update.pending("9365", manifest) == {
        "GCF_1.1": ["GCF_1.1/RefSeq-RS_2026_01"],
        "NC_2.1": ["NC_2.1/RefSeq"],
    }


def test_add_only_prints_the_bundles(root, monkeypatch, capsys):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references" / "G").mkdir(parents=True)
    wanted = {"GCF_1.1": ["G/A", "G/B"]}
    monkeypatch.setattr(update, "pending", lambda target, manifest: wanted)
    ran = []

    def run(script, *args):
        ran.append(script)
        (root / "references" / "G" / "A.yaml").write_text("files: {}\n")

    monkeypatch.setattr(update, "run", run)
    monkeypatch.setattr(update.sys, "argv", ["update.py", "--add-only", "9606"])
    update.main()
    assert ran == ["add.py"]
    assert capsys.readouterr().out.splitlines()[-1] == "Bundles: G/A"
    monkeypatch.setattr(update, "pending", lambda target, manifest: {})
    update.main()
    assert capsys.readouterr().out.splitlines() == ["Nothing to add.", "Bundles:"]


def test_run_writes_the_fixture(root, monkeypatch, capsys):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references" / "G").mkdir(parents=True)
    monkeypatch.setattr(
        update, "pending", lambda target, manifest: {"GCF_1.1": ["G/A"]}
    )
    ran = []

    def run(script, *args):
        ran.append(" ".join([script, *args]))
        (root / "references" / "G" / "A.yaml").write_text("files: {}\nmembers: hgnc\n")

    monkeypatch.setattr(update, "run", run)
    monkeypatch.setattr(update.check, "check", lambda manifest, bundles: [])
    monkeypatch.setattr(update.sys, "argv", ["update.py", "9606"])
    update.main()
    assert ran[-3:] == ["build.py G/A", "fixture.py G/A", "fixture.py --merge"]
    assert "fixture/genomes.tsv" in capsys.readouterr().out.splitlines()[-1]
