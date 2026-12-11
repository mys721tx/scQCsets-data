# SPDX-License-Identifier: GPL-3.0-or-later
import zipfile

import pytest

import common
from conftest import write_gz


def test_read_lines_gzip(root):
    write_gz(root / "raw" / "a.gff.gz", "x\ny\n")
    assert list(common.read_lines({"url": "https://h/a.gff.gz"})) == ["x\n", "y\n"]


def test_read_lines_zip_member(root):
    with zipfile.ZipFile(root / "raw" / "b.zip", "w") as archive:
        archive.writestr("one.gtf", "1\n")
        archive.writestr("two.gtf", "2\n")
    entry = {"url": "https://h/b.zip", "member": "two.gtf"}
    assert list(common.read_lines(entry)) == ["2\n"]
    assert list(common.read_lines({"url": "https://h/b.zip"})) == ["1\n", "2\n"]


def test_local_path_uses_file(root):
    entry = {"url": "https://h/latest.tsv.gz", "file": "pinned.tsv.gz"}
    assert common.local_path(entry) == root / "raw" / "pinned.tsv.gz"


def test_tsv_round_trip(tmp_path):
    path = tmp_path / "sub" / "x.tsv"
    assert common.write_tsv(path, ("a", "b"), [("1", "2"), ("3", "")]) == 2
    assert common.read_tsv(path) == [["1", "2"], ["3", ""]]


def test_manifest_round_trip_keeps_layout(root):
    shared = "# comment\ncategories:\n  mito:\n    location: mitochondrion\n"
    reference = (
        "mito: null\n"
        "categories: [mito, ribosomal]\n"
        "notes:\n"
        "  - One note.\n"
        'retrieved: "2026-11-29"\n'
    )
    (root / "references.yaml").write_text(shared)
    path = root / "references" / "GCA_1.1" / "RefSeq-1.yaml"
    path.parent.mkdir(parents=True)
    path.write_text(reference)
    manifest = common.load_manifest()
    assert list(manifest["references"]) == ["GCA_1.1/RefSeq-1"]
    common.save_manifest(manifest)
    assert (root / "references.yaml").read_text() == shared
    assert path.read_text() == reference
    assert "references" in manifest


def test_parser_splits_docstring():
    cli = common.parser("Summary line.\n\nDetails here.\n")
    assert cli.description == "Summary line."
    assert cli.epilog == "Details here."


def test_save_manifest_writes_only_given_files(root):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references" / "G").mkdir(parents=True)
    for name in ("A", "B"):
        (root / "references" / "G" / f"{name}.yaml").write_text("files: {}\n")
    manifest = common.load_manifest()
    manifest["resources"]["r"] = "new"
    manifest["references"]["G/A"]["note"] = "a"
    manifest["references"]["G/B"]["note"] = "b"
    common.save_manifest(manifest, ["G/A"], top=False)
    assert (root / "references.yaml").read_text() == "resources: {}\n"
    assert "note: a" in (root / "references" / "G" / "A.yaml").read_text()
    assert "note" not in (root / "references" / "G" / "B.yaml").read_text()
    common.save_manifest(manifest, [])
    assert "r: new" in (root / "references.yaml").read_text()


def test_references_read_on_use(root):
    (root / "references.yaml").write_text("resources: {}\n")
    folder = root / "references" / "G"
    folder.mkdir(parents=True)
    (folder / "B.yaml").write_text("taxid: 2\n")
    (folder / "A.yaml").write_text("taxid: 1\n")
    (folder / "Broken.yaml").write_text("not: [valid")
    references = common.load_manifest()["references"]
    assert list(references) == ["G/A", "G/B", "G/Broken"]
    assert len(references) == 3 and "G/A" in references and "G/Z" not in references
    assert references.loaded == {}
    assert references["G/B"]["taxid"] == 2
    assert list(references.loaded) == ["G/B"]
    with pytest.raises(KeyError):
        references["G/Z"]
    # A new bundle of a new assembly gets a new folder.
    references["H/C"] = {"taxid": 3}
    del references["G/Broken"]
    assert list(references) == ["G/A", "G/B", "H/C"]
    manifest = {"references": references}
    common.save_manifest(manifest, top=False)
    assert (root / "references" / "H" / "C.yaml").read_text() == "taxid: 3\n"
    assert "G/A" not in references.loaded


def test_request_ncbi_key(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", "secret")
    datasets = common.request("https://api.ncbi.nlm.nih.gov/datasets/v2/x")
    assert datasets.get_header("Api-key") == "secret"
    assert "secret" not in datasets.full_url
    eutils = common.request("https://eutils.ncbi.nlm.nih.gov/e/esearch.fcgi?db=sra")
    assert eutils.full_url.endswith("?db=sra&api_key=secret")
    other = common.request("https://ftp.ensembl.org/pub/x", {"Accept": "a"})
    assert "secret" not in other.full_url
    assert other.get_header("Api-key") is None
    monkeypatch.delenv("NCBI_API_KEY")
    monkeypatch.setattr(common, "ROOT", common.Path("/nonexistent"))
    assert "api_key" not in common.request("https://eutils.ncbi.nlm.nih.gov/e").full_url


def test_blast_reference():
    manifest = {
        "blast": {
            "human": "H",
            "references": [
                {"clade": 33208, "bundle": "fly"},
                {"clade": 6656, "bundle": "arthropod"},
            ],
        }
    }
    assert common.blast_reference([1, 2759, 33208, 6656, 7227], manifest) == "arthropod"
    assert common.blast_reference([1, 2759, 33208, 7711], manifest) == "fly"
    assert common.blast_reference([1, 2759, 33090], manifest) is None
    assert common.blast_reference([1], {"blast": {"human": "H"}}) is None


def test_truth_row():
    row = common.truth_row("AT1G01100", "HGNC:1", "published_table", family="P1")
    assert len(row) == len(common.TRUTH_HEADER)
    assert row[:3] == ("AT1G01100", "HGNC:1", "published_table")
    assert row[common.TRUTH_HEADER.index("family")] == "P1"
    with pytest.raises(ValueError):
        common.truth_row("a", "b", "c", nonsense="x")


def test_truth_path(root):
    assert (
        common.truth_path("hgnc", "ribosomal")
        == root / "ground_truth/hgnc/ribosomal.tsv"
    )
