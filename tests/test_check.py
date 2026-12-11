# SPDX-License-Identifier: GPL-3.0-or-later
import check
from lib import common

EXPECTED = {"name": "Vertebrata", "protein_coding": 13, "rRNA": 2, "tRNA": 22}


def mito(pc, r, t):
    rows = [["1", "ND", "protein_coding"]] * pc
    rows += [["2", "", "Mt_rRNA"]] * r + [["3", "", "Mt_tRNA"]] * t
    return rows


def test_mito_counts():
    assert check.mito_flags(mito(13, 2, 22), EXPECTED) == []
    (flag,) = check.mito_flags(mito(13, 0, 0), EXPECTED)
    assert flag == "mito_counts: rRNA 0 not 2, tRNA 0 not 22 for Vertebrata"
    assert check.mito_flags(mito(1, 0, 0), None) == []


def test_list_flags():
    assert check.list_flags("ribosomal", [], 89) == ["empty: ribosomal"]
    rows = [["1", "RPL3", "protein_coding"]] * 140
    assert check.list_flags("ribosomal", rows, 89)[0].startswith("inflated:")
    pseudo = [["1", "Rpl3-ps1", "pseudogene"]] * 30 + rows[:60]
    assert any(f.startswith("pseudogenes:") for f in check.list_flags("x", pseudo, 89))
    unnamed = [["1", "", "tRNA"]] * 30
    assert check.list_flags("mito", unnamed, None) == []
    assert check.list_flags("ribosomal", unnamed, None)[0].startswith("unnamed:")


def reference(source, accession, aliases, categories, **extra):
    return {
        "taxid": 7955,
        "assembly": {"accession": accession, "aliases": aliases},
        "annotation": {"source": source, "release": "1"},
        "categories": categories,
        **extra,
    }


def test_check_twins_and_accepted(root):
    references = {
        "GCA_1.1/RefSeq-1": reference("RefSeq", "GCF_1.1", ["GCA_1.1"], ["ribosomal"]),
        "GCA_1.1/Ensembl-1": reference(
            "Ensembl", "GCA_1.1", ["GCF_1.1"], ["ribosomal"]
        ),
        "GCA_1.1/GHOST-1": reference(
            "GHOST", "GCA_1.1", [], ["ribosomal"], accepted=["twin_mismatch"]
        ),
        "GCA_2.1/Ensembl-1": reference("Ensembl", "GCA_2.1", [], ["ribosomal"]),
    }
    sizes = {
        "GCA_1.1/RefSeq-1": 89,
        "GCA_1.1/Ensembl-1": 60,
        "GCA_1.1/GHOST-1": 60,
        "GCA_2.1/Ensembl-1": 60,
    }
    for bundle, n in sizes.items():
        rows = [(str(i), f"RPL{i}", "protein_coding") for i in range(n)]
        common.write_tsv(
            root / "bundles" / bundle / "ribosomal.tsv",
            ("gene_id", "Name", "biotype"),
            rows,
        )
    manifest = {
        "references": references,
        "categories": {"mito": {}},
        "blast": {"human": "GCA_1.1/RefSeq-1"},
    }
    results = {bundle: (new, old) for bundle, _, new, old in check.check(manifest)}
    assert results["GCA_1.1/RefSeq-1"] == ([], [])
    assert results["GCA_1.1/Ensembl-1"][0] == [
        "twin_mismatch: ribosomal 60 here, 89 in GCA_1.1/RefSeq-1"
    ]
    assert results["GCA_1.1/GHOST-1"][0] == []
    assert results["GCA_1.1/GHOST-1"][1][0].startswith("twin_mismatch:")
    # Another folder holds another assembly. It has no twin.
    assert results["GCA_2.1/Ensembl-1"] == ([], [])
    only = check.check(manifest, ["GCA_1.1/Ensembl-1"])
    assert [result[0] for result in only] == ["GCA_1.1/Ensembl-1"]
    assert only[0][2] == results["GCA_1.1/Ensembl-1"][0]
    text = check.report(check.check(manifest))
    assert "1 have new flags" in text


def test_inflated_against_the_blast_reference(root):
    references = {
        "H/RefSeq-1": reference("RefSeq", "H", [], ["ribosomal"]),
        "R/RefSeq-1": reference("RefSeq", "R", [], ["ribosomal"]),
        "T/RefSeq-1": reference(
            "RefSeq", "T", [], ["ribosomal"], blast_reference="R/RefSeq-1"
        ),
        "U/RefSeq-1": reference("RefSeq", "U", [], ["ribosomal"]),
    }
    for bundle, n in (("H", 80), ("R", 200), ("T", 250), ("U", 250)):
        common.write_tsv(
            root / "bundles" / f"{bundle}/RefSeq-1" / "ribosomal.tsv",
            ("gene_id", "Name", "biotype"),
            [(str(i), f"RPL{i}", "protein_coding") for i in range(n)],
        )
    manifest = {
        "references": references,
        "categories": {"mito": {}},
        "blast": {"human": "H/RefSeq-1"},
    }
    results = {bundle: new for bundle, _, new, _ in check.check(manifest)}
    assert results["T/RefSeq-1"] == []
    assert results["U/RefSeq-1"] == ["inflated: ribosomal has 250 genes, human has 80"]
    assert results["R/RefSeq-1"] == ["inflated: ribosomal has 200 genes, human has 80"]
