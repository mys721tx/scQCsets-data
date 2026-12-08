# SPDX-License-Identifier: GPL-3.0-or-later
import members
from conftest import gff, write_gz

HEADER = (
    "Gene1ID\tGene1Symbol\tGene1SpeciesTaxonID\tGene1SpeciesName\tGene2ID"
    "\tGene2Symbol\tGene2SpeciesTaxonID\tGene2SpeciesName\tAlgorithms"
    "\tAlgorithmsMatch\tOutOfAlgorithms\tIsBestScore\tIsBestRevScore\n"
)


def pair(left, left_taxon, right, right_taxon, best="Yes", rev="No"):
    return (
        "\t".join(
            [left, "a", f"NCBITaxon:{left_taxon}", "s", right, "b"]
            + [f"NCBITaxon:{right_taxon}", "s", "x", "9", "10", best, rev]
        )
        + "\n"
    )


class FakeBlast:
    """Answer searches from a table keyed by query name and database."""

    def __init__(self, hits):
        self.hits = hits

    def fasta(self, name, proteins, ids=None):
        return name

    def search(self, query, database, targets="50", dbsize=None):
        return [hit.split() for hit in self.hits.get((query, database), [])]


def test_number():
    assert members.number("HGNC:4823") == 4823


def test_alliance_members(tmp_path):
    path = write_gz(
        tmp_path / "orthology.tsv.gz",
        "#comment\n"
        + HEADER
        + pair("HGNC:1", 9606, "ZFIN:ZDB-GENE-1-1", 7955, best="Yes", rev="No")
        + pair("ZFIN:ZDB-GENE-2-2", 7955, "HGNC:1", 9606, best="No", rev="Yes")
        + pair("HGNC:1", 9606, "MGI:5", 10090)
        + pair("HGNC:2", 9606, "ZFIN:ZDB-GENE-3-3", 7955),
    )
    column, rows = members.alliance_members(path, {7955}, {"HGNC:1"})
    assert column == "zfin_id"
    assert rows == [
        ("ZDB-GENE-1-1", "HGNC:1", "9", "10", "Yes", "No"),
        ("ZDB-GENE-2-2", "HGNC:1", "9", "10", "Yes", "No"),
    ]
    column, rows = members.alliance_members(path, {10090}, {"HGNC:1"})
    assert (column, rows[0][0]) == ("mgi_id", "MGI:5")


def test_proteome_refseq(root):
    write_gz(
        root / "raw" / "a.gff.gz",
        gff(
            (
                "c",
                "R",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=g1;Dbxref=GeneID:1;description=ribosomal protein L3",
            ),
            ("c", "R", "CDS", 1, 9, ".", "+", "0", "Dbxref=GeneID:1;protein_id=NP_1.1"),
            ("c", "R", "CDS", 1, 9, ".", "+", "0", "Dbxref=GeneID:1;protein_id=NP_2.1"),
            (
                "c",
                "R",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=g2;Dbxref=GeneID:2;description=A-B readthrough",
            ),
            ("c", "R", "CDS", 1, 9, ".", "+", "0", "Dbxref=GeneID:2;protein_id=NP_3.1"),
        ),
    )
    write_gz(
        root / "raw" / "a.faa.gz",
        ">NP_1.1 short\nMK*\n>NP_2.1 long\nMKV\nLL*\n>NP_3.1 fusion\nMKVLLLLLL\n",
    )
    ref = {
        "annotation": {"source": "RefSeq"},
        "files": {
            "annotation": {"url": "https://h/a.gff.gz"},
            "proteins": {"url": "https://h/a.faa.gz"},
        },
    }
    assert members.proteome(ref) == {"1": "MKVLL"}


def test_proteome_ensembl_and_ghost(root):
    write_gz(
        root / "raw" / "e.fa.gz",
        ">T1.1 pep gene:ENSG00000000001.4 transcript:T1.1\nMKV*\n"
        ">T2.1 pep gene:ENSG00000000001.4\nMK\n"
        ">T3.1 pep gene:MGP_PahariEiJ_G0012678.1\nMQ\n"
        ">SPAC212.11.1:pep pep gene:SPAC212.11\nMA\n",
    )
    write_gz(root / "raw" / "k.fa.gz", ">KH.C1.1.v1.A.nonSL1-1\nMA+\n")
    ensembl = {
        "annotation": {"source": "EnsemblPlants"},
        "files": {"proteins": {"url": "https://h/e.fa.gz"}},
    }
    ghost = {
        "annotation": {"source": "GHOST"},
        "files": {"proteins": {"url": "https://h/k.fa.gz"}},
    }
    assert members.proteome(ensembl) == {
        "ENSG00000000001": "MKV",
        "MGP_PahariEiJ_G0012678": "MQ",
        "SPAC212.11": "MA",
    }
    assert members.proteome(ghost) == {"KH.C1.1": "MA"}


def test_proteins_keep_each_sequence_once(root):
    write_gz(
        root / "raw" / "y.fa.gz",
        ">KY.C1.1.v1.SL1-1\nMA*\n>KY.C1.1.v1.SL2-1\nMA\n"
        ">KY.C1.1.v2.SL1-1\nMKVLL\n>KY.C1.2.v1.SL1-1\nMA\n",
    )
    ghost = {
        "annotation": {"source": "GHOST"},
        "files": {"proteins": {"url": "https://h/y.fa.gz"}},
    }
    assert members.proteins(ghost) == [
        ("KY.C1.1", "KY.C1.1.v1.SL1-1", "MA"),
        ("KY.C1.1", "KY.C1.1.v2.SL1-1", "MKVLL"),
        ("KY.C1.2", "KY.C1.2.v1.SL1-1", "MA"),
    ]


def test_fasta(root):
    write_gz(root / "raw" / "o.faa.gz", ">WP_1 x\nMK\nV*\n>WP_2\nA\n")
    assert members.fasta({"url": "https://h/o.faa.gz"}) == {"WP_1": "MKV", "WP_2": "A"}


def test_reciprocal_in_paralog_rule():
    hits = {
        ("members", "T"): ["H1 T1 0 0 0 90", "H1 T2 0 0 0 90", "H1 T3 0 0 0 80"],
        ("candidates", "H"): [
            "T1 H1 50 100 1e-20 120",
            "T2 H2 50 100 1e-20 100",
            "T2 H1 40 100 1e-10 90",
            "T3 H3 50 100 1e-30 200",
            "T3 H1 30 100 1e-5 80",
        ],
        ("rivals", "H"): ["H1 H2 0 0 0 150", "H1 H3 0 0 0 50"],
    }
    gene_of = {"T1": "G1", "T2": "G2", "T3": "G3"}
    rows = members.reciprocal(
        FakeBlast(hits), {"H1": "RPSA"}, {}, "H", {}, "T", gene_of
    )
    assert [(row[0], row[1], row[8], row[10]) for row in rows] == [
        ("G1", "T1", "H1", ""),
        ("G2", "T2", "H2", "150"),
    ]


def test_reciprocal_keeps_a_gene_by_any_protein():
    # G1 has a member model T1 and a longer neighbor T2 under one gene ID.
    hits = {
        ("members", "T"): ["H1 T1 0 0 0 90", "H1 T2 0 0 0 30", "H1 T3 0 0 0 80"],
        ("candidates", "H"): [
            "T1 H1 50 100 1e-20 90",
            "T2 H9 50 100 1e-20 300",
            "T2 H1 30 100 1e-5 30",
            "T3 H1 50 100 1e-20 80",
        ],
    }
    gene_of = {"T1": "G1", "T2": "G1", "T3": "G1"}
    rows = members.reciprocal(
        FakeBlast(hits), {"H1": "RPSA"}, {}, "H", {}, "T", gene_of
    )
    assert [(row[0], row[1], row[7]) for row in rows] == [("G1", "T1", "90")]


def test_drop_plastid(monkeypatch):
    monkeypatch.setattr(
        members, "organelle_genes", lambda ref: {"P1": "Pt", "M1": "Mt"}
    )
    rows = [
        (gene, gene, "H", "n", "", "", "", "", "H", bits, "")
        for gene, bits in [("N1", "50"), ("N2", "50"), ("P1", "90"), ("M1", "10")]
    ]
    hits = {
        ("kept", "cyano"): ["N1 c 0 0 0 80", "N2 c 0 0 0 40", "M1 c 0 0 0 99"],
        ("kept", "alpha"): ["N1 a 0 0 0 60", "N2 a 0 0 0 45"],
    }
    ref = {"mito": "Mt", "plastid": "Pt"}
    kept = members.drop_plastid(FakeBlast(hits), rows, ref, {}, ["cyano", "alpha"])
    assert [(row[0], row[11], row[12]) for row in kept] == [
        ("N2", "40", "45"),
        ("M1", "99", ""),
    ]


def test_gene_residues_count_the_longest_protein_once():
    target = {"p0": "MA", "p1": "MKVLL", "p2": "MAAA"}
    gene_of = {"p0": "G1", "p1": "G1", "p2": "G2"}
    assert members.gene_residues(target, gene_of) == 9


def test_reciprocal_sizes_the_first_search_only():
    sizes = []

    class Sized(FakeBlast):
        def search(self, query, database, targets="50", dbsize=None):
            sizes.append((query, dbsize))
            return super().search(query, database)

    hits = {("members", "T"): ["H1 T1 0 0 0 90"]}
    members.reciprocal(Sized(hits), {"H1": "RPSA"}, {}, "H", {}, "T", {}, 9)
    assert sizes == [("members", 9), ("candidates", None)]


def test_shared_human_builds_once(tmp_path, monkeypatch):
    reads = []

    def proteome(ref):
        reads.append(ref)
        return {"1": "MKV", "2": "MAAL"}

    def database(self, name, proteins):
        self.fasta(name, proteins)
        (self.work / f"{name}.pin").write_bytes(b"")
        return self.work / name

    monkeypatch.setattr(members, "proteome", proteome)
    monkeypatch.setattr(members.Blast, "database", database)
    files = {"annotation": {"sha256": "a"}, "proteins": {"sha256": "p"}}
    manifest = {"blast": {"human": "G/H"}, "references": {"G/H": {"files": files}}}
    directory = tmp_path / "raw" / "human-db"
    human, db = members.shared_human(directory, manifest)
    assert human == {"1": "MKV", "2": "MAAL"}
    assert db == directory / "human" and (directory / "human.pin").exists()
    assert members.shared_human(directory, manifest)[0] == human
    assert len(reads) == 1
    # A new human reference builds the directory again.
    files["proteins"]["sha256"] = "q"
    members.shared_human(directory, manifest)
    assert len(reads) == 2
    assert sorted(path.name for path in directory.parent.iterdir()) == ["human-db"]
