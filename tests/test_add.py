# SPDX-License-Identifier: GPL-3.0-or-later
import json
import urllib.error

import add
import pytest

REPORT = {
    "accession": "GCF_000002035.6",
    "paired_accession": "GCA_000002035.4",
    "organism": {"tax_id": 7955, "organism_name": "Danio rerio"},
    "assembly_info": {"assembly_name": "GRCz11", "synonym": "danRer11"},
    "annotation_info": {"name": "GCF_000002035.6-RS_2024_08"},
}
RELEASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/7955/"
RS = f"{RELEASE}GCF_000002035.6-RS_2024_08/"
PREFIX = "GCF_000002035.6_GRCz11"
GCA = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/002/035/"
GFF3 = "https://ftp.ensembl.org/pub/release-116/gff3/danio_rerio/"
ASSEMBLY_REPORT = (
    "# Sequence-Name\tRole\tMolecule\tLocation\tGenBank\tRel\tRefSeq\tUnit\n"
    "1\tassembled-molecule\t1\tChromosome\tCM1.1\t=\tNC_1.1\tPrimary\n"
    "MT\tassembled-molecule\tMT\tMitochondrion\tCM9.1\t=\tNC_002333.2\tnon-nuclear\n"
)

PAGES = {
    "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/7955": json.dumps(
        {"taxonomy_nodes": [{"taxonomy": {"lineage": [1, 7742, 7954]}}]}
    ),
    RS: f'<a href="{PREFIX}_genomic.gff.gz">x</a>',
    f"{RS}md5checksums.txt": (
        f"aa  ./{PREFIX}_genomic.gff.gz\nbb  ./{PREFIX}_assembly_report.txt\n"
        f"cc  ./{PREFIX}_protein.faa.gz\n"
    ),
    f"{RS}{PREFIX}_assembly_report.txt": ASSEMBLY_REPORT,
    "https://rest.ensembl.org/info/genomes/taxonomy/7955": json.dumps(
        [
            {
                "name": "danio_rerio",
                "division": "EnsemblVertebrates",
                "assembly_accession": "GCA_000002035.4",
                "assembly_name": "GRCz11",
                "assembly_ucsc": None,
            }
        ]
    ),
    "https://rest.ensembl.org/info/data": json.dumps({"releases": [116]}),
    f"{GFF3}CHECKSUMS": (
        "55844 17038 Danio_rerio.GRCz11.116.gff3.gz\n"
        "00001 2 Danio_rerio.GRCz11.116.chr.gff3.gz\n"
        "00003 4 Danio_rerio.GRCz11.116.chromosome.1.gff3.gz\n"
        "00005 6 Danio_rerio.GRCz11.116.chromosome.MT.gff3.gz\n"
    ),
    GCA: '<a href="GCA_000002035.4_GRCz11/">x</a>',
    f"{GCA}GCA_000002035.4_GRCz11/md5checksums.txt": (
        "dd  ./GCA_000002035.4_GRCz11_assembly_report.txt\n"
    ),
}


@pytest.fixture
def network(monkeypatch):
    def fake(url, attempts=6):
        if url not in PAGES:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        return PAGES[url].encode()

    monkeypatch.setattr(add, "get", fake)


MANIFEST = {
    "members": {"hgnc": {"taxa": [9606]}, "zfin": {"alliance": True, "taxa": [7955]}},
    "blast": {"human": "GCF_000001405.40__RefSeq-RS_2026_11"},
}


@pytest.mark.parametrize(
    ("name", "label"),
    [
        ("GCF_000001405.40-RS_2026_11", "RS_2026_11"),
        ("NCBI Sus scrofa Annotation Release 106", "106"),
        ("FlyBase Release 6.54", "FlyBase_6.54"),
        ("WormBase WS298", "WormBase_WS298"),
    ],
)
def test_release_label(name, label):
    assert add.release_label(name) == label


def test_checksums_strip_padding(monkeypatch):
    monkeypatch.setattr(
        add, "get", lambda url: b"02333 105838 a.gff3.gz\nff  ./b.txt\n"
    )
    assert add.checksums("x") == {"a.gff3.gz": "2333 105838", "b.txt": "ff"}


def test_member_source():
    assert add.member_source(7955, MANIFEST) == "zfin"
    assert add.member_source(9823, MANIFEST) == "blast"


def test_categories():
    assert list(add.categories("MT", [1, 7742])) == list(add.CATEGORIES)
    assert list(add.categories(None, [1, 33208])) == ["ribosomal", "mito_ribosomal"]


def test_refseq_and_ensembl_entries(network):
    bundle, ref, taxa = add.refseq_entry(REPORT, MANIFEST, None)
    assert bundle == "GCF_000002035.6__RefSeq-RS_2024_08"
    assert ref["mito"] == "NC_002333.2"
    assert ref["members"] == "zfin"
    assert list(ref["categories"]) == list(add.CATEGORIES)
    assert list(ref["assembly"]["aliases"]) == ["GCA_000002035.4", "danRer11"]
    assert ref["files"]["annotation"]["md5"] == "aa"
    assert "proteins" not in ref["files"]
    assert "notes" not in ref

    twin, ensembl = add.ensembl_entry(REPORT, ref, taxa)
    assert twin == "GCA_000002035.4__Ensembl-116"
    assert ensembl["mito"] == "MT"
    assert ensembl["annotation"]["release"] == "116"
    assert ensembl["files"]["annotation"]["sum"] == "55844 17038"
    assert ensembl["files"]["assembly_report"]["md5"] == "dd"
    assert list(ensembl["assembly"]["aliases"]) == ["GCF_000002035.6", "danRer11"]


def test_missing_refseq_mito_gets_a_note(network, monkeypatch):
    monkeypatch.setitem(
        PAGES,
        f"{RS}{PREFIX}_assembly_report.txt",
        ASSEMBLY_REPORT.replace("NC_002333.2", "na"),
    )
    _, ref, _ = add.refseq_entry(REPORT, MANIFEST, None)
    assert ref["mito"] is None
    assert "mito" not in ref["categories"]
    assert "CM9.1" in ref["notes"][0]


def test_blast_species_get_proteins(network):
    manifest = {**MANIFEST, "members": {"hgnc": {"taxa": [9606]}}}
    _, ref, _ = add.refseq_entry(REPORT, manifest, None)
    assert ref["members"] == "blast"
    assert ref["files"]["proteins"]["md5"] == "cc"


def test_share_aliases():
    refseq = {"assembly": {"aliases": ["GCA_1.1"]}}
    ensembl = {"assembly": {"aliases": ["GCF_1.1", "ci2"]}}
    add.share_aliases(refseq, ensembl)
    assert list(refseq["assembly"]["aliases"]) == ["GCA_1.1", "ci2"]
