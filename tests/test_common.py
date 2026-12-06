# SPDX-License-Identifier: GPL-3.0-or-later
import zipfile

import common
import pytest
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
    (root / "references").mkdir()
    (root / "references" / "GCF_1.1__RefSeq-1.yaml").write_text(reference)
    manifest = common.load_manifest()
    assert list(manifest["references"]) == ["GCF_1.1__RefSeq-1"]
    common.save_manifest(manifest)
    assert (root / "references.yaml").read_text() == shared
    assert (root / "references" / "GCF_1.1__RefSeq-1.yaml").read_text() == reference
    assert "references" in manifest


def test_parser_splits_docstring():
    cli = common.parser("Summary line.\n\nDetails here.\n")
    assert cli.description == "Summary line."
    assert cli.epilog == "Details here."


def test_save_manifest_writes_only_given_files(root):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references").mkdir()
    for bundle in ("A", "B"):
        (root / "references" / f"{bundle}.yaml").write_text("files: {}\n")
    manifest = common.load_manifest()
    manifest["resources"]["r"] = "new"
    manifest["references"]["A"]["note"] = "a"
    manifest["references"]["B"]["note"] = "b"
    common.save_manifest(manifest, ["A"], top=False)
    assert (root / "references.yaml").read_text() == "resources: {}\n"
    assert "note: a" in (root / "references" / "A.yaml").read_text()
    assert "note" not in (root / "references" / "B.yaml").read_text()
    common.save_manifest(manifest, [])
    assert "r: new" in (root / "references.yaml").read_text()


def test_references_read_on_use(root):
    (root / "references.yaml").write_text("resources: {}\n")
    (root / "references").mkdir()
    (root / "references" / "B.yaml").write_text("taxid: 2\n")
    (root / "references" / "A.yaml").write_text("taxid: 1\n")
    (root / "references" / "Broken.yaml").write_text("not: [valid")
    references = common.load_manifest()["references"]
    assert list(references) == ["A", "B", "Broken"]
    assert len(references) == 3 and "A" in references and "Z" not in references
    assert references.loaded == {}
    assert references["B"]["taxid"] == 2
    assert list(references.loaded) == ["B"]
    with pytest.raises(KeyError):
        references["Z"]
    references["C"] = {"taxid": 3}
    del references["Broken"]
    assert list(references) == ["A", "B", "C"]
    manifest = {"references": references}
    common.save_manifest(manifest, top=False)
    assert (root / "references" / "C.yaml").read_text() == "taxid: 3\n"
    assert "A" not in references.loaded
