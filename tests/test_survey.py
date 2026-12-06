# SPDX-License-Identifier: GPL-3.0-or-later
import io
import json
import tarfile

import pycurl
import pytest
import survey

# 1 root, 2759 Eukaryota, 2 Bacteria, 40674 Mammalia, 9606 Homo sapiens,
# 63221 a subspecies of it, 9605 the genus Homo, 4751 Fungi, 4932 yeast,
# 562 E. coli. 99 was merged into 4932.
NODES = [
    (1, 1, "no rank"),
    (2759, 1, "superkingdom"),
    (2, 1, "superkingdom"),
    (40674, 2759, "class"),
    (9605, 40674, "genus"),
    (9606, 9605, "species"),
    (63221, 9606, "subspecies"),
    (4751, 2759, "kingdom"),
    (4932, 4751, "species"),
    (562, 2, "species"),
]


def dmp(*rows):
    return ["\t|\t".join(map(str, row)) + "\t|\n" for row in rows]


def taxonomy():
    return survey.Taxonomy(
        dmp(*NODES),
        dmp(
            (9606, "Homo sapiens", "", "scientific name"),
            (9606, "human", "", "genbank common name"),
        ),
        dmp((99, 4932)),
    )


def ensembl(*taxa):
    header = "#name\tspecies\tdivision\ttaxonomy_id\n"
    return io.StringIO(header + "".join(f"x\tx\tD\t{t}\n" for t in taxa))


def refseq(*rows):
    lines = ["##  See README\n", "#assembly_accession\n"]
    for accession, taxid, category, status, provider in rows:
        row = [""] * 38
        row[0], row[4], row[6], row[10], row[31] = (
            accession,
            category,
            taxid,
            status,
            provider,
        )
        lines.append("\t".join(map(str, row)) + "\n")
    return io.StringIO("".join(lines))


def test_place():
    tree = taxonomy()
    assert tree.place(63221) == (9606, "mammals")
    assert tree.place(9605) == (None, "mammals")
    assert tree.place(99) == (4932, "fungi")
    assert tree.place(562) == (None, None)
    assert tree.place(12345) == (None, None)
    assert tree.name == {9606: "Homo sapiens"}


def test_survey():
    result = survey.Survey(taxonomy())
    for taxid in survey.ensembl_taxa(ensembl(9606, 63221, 562, 9605)):
        result.add(taxid, "ensembl")
    metadata = json.dumps([{"taxonomy_id": 99}])
    for taxid in survey.rapid_release_taxa(metadata):
        result.add(taxid, "rapid_release")
    counted = result.add_refseq(
        survey.refseq_genomes(
            refseq(
                ("GCF_1.1", 9606, "reference genome", "latest", "NCBI RefSeq"),
                ("GCF_2.1", 9606, "na", "latest", "NCBI RefSeq"),
                ("GCF_3.1", 9606, "na", "replaced", "NCBI RefSeq"),
                ("GCF_4.1", 4932, "reference genome", "latest", "SGD"),
                ("GCF_5.1", 562, "reference genome", "latest", "NCBI RefSeq"),
            )
        )
    )
    assert counted == (4, 3)
    assert list(result.rows()) == [
        [4932, "", "fungi", 0, 1, 1, 0, "GCF_4.1"],
        [9606, "Homo sapiens", "mammals", 2, 0, 2, 2, "GCF_1.1"],
    ]
    assert result.unplaced == {"ensembl": 1}
    summary = {
        row[0]: dict(zip(survey.SUMMARY, row, strict=True)) for row in result.summary()
    }
    assert summary["mammals"]["annotated_both"] == 1
    assert summary["fungi"]["ensembl"] == 0
    assert summary["fungi"]["both"] == 1
    assert summary["fungi"]["annotated_either"] == 1
    assert summary["total"]["species"] == 2
    assert summary["plants"]["species"] == 0


def test_from_dump(tmp_path):
    path = tmp_path / "taxdump.tar.gz"
    with tarfile.open(path, "w:gz") as archive:
        for name, lines in (
            ("nodes.dmp", dmp(*NODES)),
            ("names.dmp", dmp((9606, "Homo sapiens", "", "scientific name"))),
            ("merged.dmp", dmp((99, 4932))),
        ):
            data = "".join(lines).encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            archive.addfile(info, io.BytesIO(data))
    tree = survey.Taxonomy.from_dump(path)
    assert tree.place(99) == (4932, "fungi")
    assert tree.name[9606] == "Homo sapiens"


def test_download(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(
        survey, "fetch", lambda url, part: part.write_bytes(b"x" * 10**6)
    )
    (tmp_path / "ensembl.txt").write_text("cached")
    survey.download(tmp_path, cached=True)
    err = capsys.readouterr().err
    assert "download 1/5 cached ensembl.txt" in err
    assert "download 2/5 fetching https://ftp.ensemblgenomes" in err
    assert "fetched taxdump.tar.gz (1.0 MB in 0s)" in err
    assert (tmp_path / "taxdump.tar.gz").stat().st_size == 10**6
    assert not list(tmp_path.glob("*.part"))


def test_fetch(tmp_path, monkeypatch, capsys):
    source = tmp_path / "source.txt"
    source.write_bytes(b"genomes\n" * 100_000)
    target = tmp_path / "target.txt"
    target.write_bytes(b"stale")
    monkeypatch.setattr(survey, "PROGRESS", 0)
    survey.fetch(source.as_uri(), target)
    assert target.read_bytes() == source.read_bytes()
    assert "target.txt" in capsys.readouterr().err


def test_fetch_fails(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(survey, "ATTEMPTS", 2)
    monkeypatch.setattr(survey.time, "sleep", lambda seconds: None)
    with pytest.raises(pycurl.error):
        survey.fetch((tmp_path / "missing").as_uri(), tmp_path / "target.txt")
    assert "attempt 1 failed at 0.0 MB" in capsys.readouterr().err
