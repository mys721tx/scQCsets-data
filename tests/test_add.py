# SPDX-License-Identifier: GPL-3.0-or-later
import io
import json
import urllib.error

import pytest

import add
import common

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
    "blast": {"human": "GCA_000001405.29/RefSeq-RS_2026_11"},
}


@pytest.mark.parametrize(
    ("name", "label"),
    [
        ("GCF_000001405.40-RS_2026_11", "RS_2026_11"),
        ("NCBI Sus scrofa Annotation Release 106", "106"),
        ("FlyBase Release 6.54", "FlyBase_6.54"),
        ("WormBase WS298", "WormBase_WS298"),
        ("Annotation submitted by Université Laval", "2021-12-10"),
        ("Annotation submitted by LNBR/CNPEM", "2021-12-10"),
    ],
)
def test_release_label(name, label):
    assert add.release_label({"name": name, "release_date": "2021-12-10"}) == label


def test_refseq_bundle():
    report = {"accession": "GCF_1.2", "paired_accession": "GCA_1.3"}
    assert add.refseq_bundle(report, "RS_2026_11") == "GCA_1.3/RefSeq-RS_2026_11"
    assert add.refseq_bundle({"accession": "GCF_1.2"}, "1") == "GCF_1.2/RefSeq-1"


def test_dated_release_stays_text():
    report = {"organism": {"organism_name": "x", "tax_id": 1}}
    ref = add.entry(
        report,
        "GCF_1.1",
        "a",
        [],
        "RefSeq",
        "2021-12-10",
        None,
        None,
        "blast",
        [1],
        [],
        {},
    )
    stream = io.StringIO()
    common.yaml().dump(ref, stream)
    assert 'release: "2021-12-10"' in stream.getvalue()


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
    assert bundle == "GCA_000002035.4/RefSeq-RS_2024_08"
    assert ref["mito"] == "NC_002333.2"
    assert ref["members"] == "zfin"
    assert list(ref["categories"]) == list(add.CATEGORIES)
    assert list(ref["assembly"]["aliases"]) == ["GCA_000002035.4", "danRer11"]
    assert ref["files"]["annotation"]["md5"] == "aa"
    assert "proteins" not in ref["files"]
    assert "notes" not in ref

    twin, ensembl = add.ensembl_entry(REPORT, ref, taxa)
    assert twin == "GCA_000002035.4/Ensembl-116"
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
    refseq = {"assembly": {"accession": "GCF_1.1", "aliases": ["GCA_1.1"]}}
    ensembl = {"assembly": {"accession": "GCA_1.2", "aliases": ["GCF_1.1", "ci2"]}}
    add.share_aliases(refseq, ensembl)
    assert list(refseq["assembly"]["aliases"]) == ["GCA_1.1", "GCA_1.2", "ci2"]
    refseq = {"assembly": {"accession": "GCF_1.1", "aliases": ["GCA_1.1"]}}
    add.share_aliases(refseq, {"assembly": {"accession": "GCA_1.2", "aliases": []}})
    assert refseq["assembly"]["aliases"] == ["GCA_1.1"]


@pytest.mark.parametrize("same", [True, False])
def test_twin_of_another_genbank_version(network, monkeypatch, same):
    genomes = json.loads(PAGES["https://rest.ensembl.org/info/genomes/taxonomy/7955"])
    genomes[0] = {**genomes[0], "assembly_accession": "GCA_000002035.5"}
    monkeypatch.setitem(
        PAGES,
        "https://rest.ensembl.org/info/genomes/taxonomy/7955",
        json.dumps(genomes),
    )
    newer = f"{GCA}GCA_000002035.5_GRCz11/"
    report = f"{GCA}GCA_000002035.4_GRCz11/GCA_000002035.4_GRCz11_assembly_report.txt"
    monkeypatch.setitem(
        PAGES,
        GCA,
        '<a href="GCA_000002035.4_GRCz11/">x</a>'
        '<a href="GCA_000002035.5_GRCz11/">x</a>',
    )
    monkeypatch.setitem(
        PAGES,
        f"{newer}md5checksums.txt",
        "ee  ./GCA_000002035.5_GRCz11_assembly_report.txt\n",
    )
    monkeypatch.setitem(PAGES, report, ASSEMBLY_REPORT)
    monkeypatch.setitem(
        PAGES,
        f"{newer}GCA_000002035.5_GRCz11_assembly_report.txt",
        ASSEMBLY_REPORT if same else ASSEMBLY_REPORT.replace("CM1.1", "CM1.2"),
    )
    _, ref, taxa = add.refseq_entry(REPORT, MANIFEST, None)
    twin, ensembl = add.ensembl_entry(REPORT, ref, taxa)
    add.share_aliases(ref, ensembl)
    # The same sequences put both annotations in the folder of the RefSeq pair.
    folder = "GCA_000002035.4" if same else "GCA_000002035.5"
    assert twin == f"{folder}/Ensembl-116"
    if same:
        assert list(ensembl["assembly"]["aliases"]) == [
            "GCF_000002035.6",
            "GCA_000002035.4",
            "danRer11",
        ]
        assert list(ref["assembly"]["aliases"]) == [
            "GCA_000002035.4",
            "danRer11",
            "GCA_000002035.5",
        ]
        assert "notes" not in ensembl
    else:
        assert list(ensembl["assembly"]["aliases"]) == []
        assert list(ref["assembly"]["aliases"]) == ["GCA_000002035.4", "danRer11"]
        assert "different sequences" in ensembl["notes"][0]


SEARCH = add.MITO_SEARCH.format(add.EUTILS, 9365)
SUMMARY = f"{add.EUTILS}/esummary.fcgi?db=nuccore&retmode=json&id="


def summary(*docs):
    return json.dumps(
        {"result": {"uids": [d["uid"] for d in docs], **{d["uid"]: d for d in docs}}}
    )


HEDGEHOG = {
    "uid": "1",
    "accessionversion": "NC_002080.2",
    "genome": "mitochondrion",
    "organism": "Erinaceus europaeus",
    "taxid": 9365,
    "title": "Erinaceus europaeus mitochondrion, complete genome",
}


def test_mito_records(network, monkeypatch):
    monkeypatch.setitem(
        PAGES, SEARCH, json.dumps({"esearchresult": {"idlist": ["1", "2", "3"]}})
    )
    other = {**HEDGEHOG, "uid": "2", "accessionversion": "NW_1.1"}
    plastid = {**HEDGEHOG, "uid": "3", "accessionversion": "NC_3.1", "genome": "x"}
    monkeypatch.setitem(PAGES, SUMMARY + "1,2,3", summary(HEDGEHOG, other, plastid))
    assert add.mito_records(9365) == ["NC_002080.2"]
    monkeypatch.setitem(PAGES, SEARCH, json.dumps({"esearchresult": {"idlist": []}}))
    assert add.mito_records(9365) == []


def test_mito_entry(network, monkeypatch):
    monkeypatch.setitem(PAGES, SUMMARY + "NC_002080.2", summary(HEDGEHOG))
    bundle, ref = add.mito_entry("NC_002080.2")
    assert bundle == "NC_002080.2/RefSeq"
    assert (ref["organism"], ref["taxid"], ref["mito"]) == (
        "Erinaceus europaeus",
        9365,
        "NC_002080.2",
    )
    assert ref["members"] is None
    assert list(ref["categories"]) == ["mito"]
    assert ref["files"]["annotation"]["file"] == "NC_002080.2.gff3"
    assert "id=NC_002080.2&rettype=gff3" in ref["files"]["annotation"]["url"]
    assert "complete genome" in ref["notes"][0]


def test_ensembl_genomes_collection(network, monkeypatch):
    base = "https://ftp.ebi.ac.uk/ensemblgenomes/pub/protists/release-63"
    name = "cryptomonas_paramecium_gca_000194455"
    folder = f"protists_cryptophyta1_collection/{name}"
    report = {**REPORT, "organism": {**REPORT["organism"], "tax_id": 2898}}
    genome = {
        "name": name,
        "division": "EnsemblProtists",
        "assembly_accession": "GCA_000002035.4",
        "assembly_name": "ASM19445v1",
        "assembly_ucsc": None,
    }
    pages = {
        "https://rest.ensembl.org/info/genomes/taxonomy/2898": json.dumps([genome]),
        "https://rest.ensembl.org/info/eg_version": json.dumps({"version": 63}),
        f"{base}/species_EnsemblProtists.txt": (
            "#name\tspecies\t" + "x\t" * 11 + "core_db\n"
            f"C\t{name}\t" + "x\t" * 11 + "protists_cryptophyta1_collection_core_63\n"
        ),
        f"{base}/gff3/{folder}/CHECKSUMS": "33386 34 C.ASM19445v1.63.gff3.gz\n",
    }
    for url, page in pages.items():
        monkeypatch.setitem(PAGES, url, page)
    _, ref, taxa = add.refseq_entry(REPORT, MANIFEST, None)
    twin, ensembl = add.ensembl_entry(report, ref, taxa)
    assert twin == "GCA_000002035.4/EnsemblProtists-63"
    url = ensembl["files"]["annotation"]["url"]
    assert url == f"{base}/gff3/{folder}/C.ASM19445v1.63.gff3.gz"


def test_release_of_an_older_version_is_skipped(network, monkeypatch):
    latest = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/"
    folder = f"{latest}{PREFIX}/"
    old = PREFIX.replace(".6_", ".5_")
    monkeypatch.setitem(PAGES, RS, f'<a href="{old}_genomic.gff.gz">x</a>')
    monkeypatch.setitem(PAGES, latest, f'<a href="{PREFIX}/">x</a>')
    assert add.refseq_directory(REPORT) == (folder, False)


def test_get_waits_longer_after_each_refusal(monkeypatch):
    waits = []
    monkeypatch.setattr(add.time, "sleep", waits.append)

    def refuse(request, timeout):
        raise urllib.error.URLError(ConnectionRefusedError(111, "refused"))

    monkeypatch.setattr(add.urllib.request, "urlopen", refuse)
    with pytest.raises(urllib.error.URLError):
        add.get("https://h/x", attempts=7)
    assert waits == [2, 4, 8, 16, 32, 60]


def test_with_reference():
    ref = add.CommentedMap(members="blast", categories=["ribosomal"])
    add.with_reference(ref, "R")
    assert list(ref) == ["members", "blast_reference", "categories"]
    assert ref["blast_reference"] == "R"
    curated = add.CommentedMap(members="sgd", categories=["ribosomal"])
    add.with_reference(curated, "R")
    assert "blast_reference" not in curated
    add.with_reference(ref := add.CommentedMap(members="blast"), None)
    assert "blast_reference" not in ref
