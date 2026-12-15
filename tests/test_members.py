# SPDX-License-Identifier: GPL-3.0-or-later
import json
import zipfile

import pytest

from conftest import gff, write_gz
from lib import common, members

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
    rows = members.alliance_members(path, {7955}, {"HGNC:1"})
    assert rows == [
        ("ZDB-GENE-1-1", "HGNC:1", "9", "10", "Yes", "No"),
        ("ZDB-GENE-2-2", "HGNC:1", "9", "10", "Yes", "No"),
    ]
    rows = members.alliance_members(path, {10090}, {"HGNC:1"})
    assert rows[0][0] == "MGI:5"


def hgnc_answer(*docs):
    return json.dumps({"response": {"numFound": len(docs), "docs": list(docs)}})


def test_hgnc_group_members(root):
    hba1 = {"hgnc_id": "HGNC:4823", "symbol": "HBA1", "locus_type": "gene"}
    hba2 = {"hgnc_id": "HGNC:4824", "symbol": "HBA2", "locus_type": "gene"}
    hbb = {"hgnc_id": "HGNC:4830", "symbol": "HBB", "locus_type": "gene"}
    hba1["mgd_id"] = ["MGI:96015"]
    hba2["mgd_id"] = ["MGI:96015", "MGI:7"]
    (root / "raw" / "g1.json").write_text(hgnc_answer(hba1, hba2))
    (root / "raw" / "g2.json").write_text(hgnc_answer(hba2, hbb))
    resources = {
        "hgnc_group_1": {"url": "https://h/1", "file": "g1.json"},
        "hgnc_group_2": {"url": "https://h/2", "file": "g2.json"},
    }
    records = members.hgnc_group_members({"resources": resources}, [1, 2])
    assert members.hgnc_members(records) == [
        ("HGNC:4823", "HBA1", "gene"),
        ("HGNC:4824", "HBA2", "gene"),
        ("HGNC:4830", "HBB", "gene"),
    ]
    assert members.mgi_members(records) == [
        ("MGI:7", "HGNC:4824"),
        ("MGI:96015", "HGNC:4823"),
        ("MGI:96015", "HGNC:4824"),
    ]


def test_uniprot_families(root):
    (root / "raw" / "u.tsv").write_text(
        "Entry\tProtein names\tHGNC\n"
        "P1\tLarge ribosomal subunit protein uL1m (39S L1)\tHGNC:14275;\n"
        "P2\tSmall ribosomal subunit protein eS31 (Ubiquitin)\tHGNC:3;HGNC:20;\n"
    )
    manifest = {"resources": {"uniprot_ribosomal_human": {"url": "x", "file": "u.tsv"}}}
    assert members.uniprot_families(manifest) == {
        "uL1m": {"HGNC:14275"},
        "eS31": {"HGNC:3", "HGNC:20"},
    }


def test_alliance_truth():
    rows = members.alliance_truth(
        [
            ("S1", "HGNC:1", "4", "9", "Yes", "No", "CPX-1"),
            ("S2", "", "", "", "", "", "CPX-2"),
            ("ZDB-GENE-1-1", "HGNC:2", "9", "10", "Yes", "Yes"),
        ]
    )
    named = [dict(zip(common.TRUTH_HEADER, row, strict=True)) for row in rows]
    assert named[0]["evidence"] == "alliance"
    assert named[0]["algorithms_match"] == "4"
    assert named[0]["complex"] == "CPX-1"
    assert (named[1]["hgnc_id"], named[1]["evidence"]) == ("", "complex_portal")
    assert (named[2]["is_best_rev_score"], named[2]["complex"]) == ("Yes", "")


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
        ("rivals", "H"): ["H1 H2 0 90 0 150", "H1 H3 0 90 0 50"],
    }
    gene_of = {"T1": "G1", "T2": "G2", "T3": "G3"}
    human = {"H1": "M" * 100}
    rows = members.reciprocal(
        FakeBlast(hits), {"H1": "RPSA"}, human, "H", {}, "T", gene_of
    )
    assert [(row[0], row[1], row[8], row[10]) for row in rows] == [
        ("G1", "T1", "H1", ""),
        ("G2", "T2", "H2", "150"),
    ]


def test_reciprocal_shared_domain_is_not_a_paralog():
    # U1 fuses ubiquitin to a ribosomal protein. U2 is plain ubiquitin.
    # T1 is ubiquitin-like and ties between them. T2 is the fusion itself.
    hits = {
        ("members", "T"): ["U1 T1 0 0 0 90", "U1 T2 0 0 0 250"],
        ("candidates", "H"): [
            "T1 U1 58 76 1e-20 90 1 76 1 76",
            "T1 U2 58 76 1e-20 90 1 76 1 76",
            "T2 U1 95 128 1e-60 250 1 128 1 128",
            "T2 U2 95 76 1e-40 140 1 76 1 76",
        ],
        ("rivals", "H"): ["U1 U2 100 76 1e-40 150 1 76 1 76"],
    }
    human = {"U1": "M" * 128, "U2": "M" * 229}
    rows = members.reciprocal(FakeBlast(hits), {"U1": "UBA52"}, human, "H", {}, "T", {})
    assert [(row[0], row[8]) for row in rows] == [("T2", "U1")]


def test_reciprocal_near_rival():
    # T1 is ubiquitin-like. Its hit on the fusion U1 barely beats plain
    # ubiquitin U2 and lies within the ubiquitin part. T2 is the fusion.
    # T4 covers all of U1 and nearly ties with U2. T3 nearly ties with H2.
    # H2 is a full-length in-paralog of the member H1. T5 is a readthrough.
    # Its other half hits R. R does not align to H1.
    hits = {
        ("members", "T"): [
            "U1 T1 0 0 0 92",
            "U1 T2 0 0 0 257",
            "H1 T3 0 0 0 200",
            "U1 T4 0 0 0 164",
            "H1 T5 0 0 0 201",
        ],
        ("candidates", "H"): [
            "T1 U1 58 76 1e-26 92.4 1 76 1 76",
            "T1 U2 57 77 1e-24 91.7 1 77 1 77",
            "T2 U1 97 128 1e-90 257 1 128 1 128",
            "T2 U2 95 76 1e-40 150 1 76 1 76",
            "T3 H1 80 100 1e-60 200 1 100 1 100",
            "T3 H2 78 100 1e-58 195 1 100 1 100",
            "T4 U1 60 128 1e-40 164 1 128 1 128",
            "T4 U2 90 76 1e-38 152 1 76 1 76",
            "T5 H1 80 119 1e-60 201 140 257 64 182",
            "T5 R 70 139 1e-58 197 8 146 47 208",
        ],
        ("rivals", "H"): [
            "U1 U2 100 76 1e-40 150 1 76 1 76",
            "H1 H2 90 98 1e-60 210 1 98 1 98",
        ],
    }
    human = {"U1": "M" * 128, "U2": "M" * 381, "H1": "M" * 100}
    rows = members.reciprocal(
        FakeBlast(hits), {"U1": "RPL40B", "H1": "RPSA"}, human, "H", {}, "T", {}
    )
    assert [(row[0], row[2]) for row in rows] == [
        ("T2", "U1"),
        ("T3", "H1"),
        ("T4", "U1"),
        ("T5", "H1"),
    ]


def test_reciprocal_exact_tie_favors_the_member():
    # H1 is RPSA. H2 is RPSA2, a full-length copy outside the list. T1 is
    # RPSA and scores the same against both. T2 is a retrocopy that scores
    # one bit lower against H2.
    hits = {
        ("members", "T"): ["H1 T1 0 0 0 598", "H1 T2 0 0 0 594"],
        ("candidates", "H"): [
            "T1 H2 97 295 1e-180 598 1 295 1 295",
            "T1 H1 97 295 1e-180 598 1 295 1 295",
            "T2 H1 96 295 1e-180 594 1 295 1 295",
            "T2 H2 96 295 1e-180 593 1 295 1 295",
        ],
        ("rivals", "H"): ["H1 H2 97 295 1e-180 595 1 295 1 295"],
    }
    human = {"H1": "M" * 295, "H2": "M" * 295}
    rows = members.reciprocal(FakeBlast(hits), {"H1": "RPSA"}, human, "H", {}, "T", {})
    assert [(row[0], row[2], row[8]) for row in rows] == [
        ("T1", "H1", "H1"),
        ("T2", "H1", "H1"),
    ]


def chimera_hits():
    # T1 fuses part of the member H1 to S. S is no member. H1 and S tie
    # and share no alignment. T2 is H1 itself and ties its in-paralog H2.
    return {
        ("members", "T"): ["H1 T1 0 0 0 115", "H1 T2 0 0 0 598"],
        ("candidates", "H"): [
            "T1 H1 80 66 1e-30 115 7 72 144 209",
            "T1 S 36 236 1e-30 115 95 322 1 188",
            "T2 H1 97 295 1e-180 598 1 295 1 295",
            "T2 H2 97 295 1e-180 598 1 295 1 295",
        ],
        ("rivals", "H"): ["H1 H2 97 295 1e-180 595 1 295 1 295"],
    }


@pytest.mark.parametrize(
    "rules, kept",
    [
        (members.Rules(), ["T2"]),
        (members.Rules("member"), ["T1", "T2"]),
        (members.Rules("nonmember"), []),
    ],
)
def test_reciprocal_tie_rules(rules, kept):
    human = {"H1": "M" * 295, "H2": "M" * 295, "S": "M" * 188}
    rows = members.reciprocal(
        FakeBlast(chimera_hits()), {"H1": "RPSA"}, human, "H", {}, "T", {}, rules=rules
    )
    assert [row[0] for row in rows] == kept


@pytest.mark.parametrize(
    "coverage, kept",
    [(None, ["T1", "T2"]), ("inparanoid", ["T2"]), ("oma", ["T2"])],
)
def test_reciprocal_coverage_rules(coverage, kept):
    human = {"H1": "M" * 295, "H2": "M" * 295, "S": "M" * 188}
    target = {"T1": "M" * 348, "T2": "M" * 295}
    rules = members.Rules("member", coverage=coverage)
    rows = members.reciprocal(
        FakeBlast(chimera_hits()),
        {"H1": "RPSA"},
        human,
        "H",
        target,
        "T",
        {},
        rules=rules,
    )
    assert [row[0] for row in rows] == kept


@pytest.mark.parametrize(
    "rule, part, lengths, passes",
    [
        # The ubiquitin-like protein of the tie rerun. It passes InParanoid
        # and fails OMA.
        ("inparanoid", [1, 94, 8, 109, 94, 102], (133, 163), True),
        ("oma", [1, 94, 8, 109, 94, 102], (133, 163), False),
        ("inparanoid", [1, 40, 1, 295, 40, 295], (295, 295), False),
        ("oma", [1, 295, 1, 295, 295, 295], (295, 295), True),
    ],
)
def test_covered(rule, part, lengths, passes):
    assert members.covered(rule, part, *lengths) is passes


def test_reciprocal_chimera_rule():
    # T1 hits H1 with residues 7 to 72 and S with residues 95 to 322. H1
    # and S share no alignment. T2 also hits H2. H2 is an in-paralog of
    # H1.
    human = {"H1": "M" * 295, "H2": "M" * 295, "S": "M" * 188}
    rows = members.reciprocal(
        FakeBlast(chimera_hits()),
        {"H1": "RPSA"},
        human,
        "H",
        {},
        "T",
        {},
        rules=members.Rules("member", chimera=True),
    )
    assert [row[0] for row in rows] == ["T2"]


def test_reciprocal_distance_rank():
    # T1 hits the non-member S with a higher bitscore. Its hit on H1 is
    # closer by identity.
    hits = {
        ("members", "T"): ["H1 T1 0 0 0 90"],
        ("candidates", "H"): [
            "T1 S 40 300 1e-30 120 1 300 1 300",
            "T1 H1 90 100 1e-20 90 1 100 1 100",
        ],
    }
    human = {"H1": "M" * 100, "S": "M" * 300}
    for rank, kept in [("bits", []), ("distance", ["T1"])]:
        rules = members.Rules(rank=rank)
        rows = members.reciprocal(
            FakeBlast(hits), {"H1": "RPSA"}, human, "H", {}, "T", {}, rules=rules
        )
        assert [row[0] for row in rows] == kept


def test_kimura():
    assert members.kimura(100) == 0
    assert members.kimura(0) == float("inf")
    assert 0.1 < members.kimura(90) < 0.12


def test_length_fit_recovers_a_line():
    # Each bitscore is 10 times the square root of the product of lengths.
    target = {f"T{n}": "M" * n for n in range(10, 200)}
    human = {"H": "M" * 100}
    hits = [
        [key, "H", "0", "0", "0", str(10 * (len(seq) * 100) ** 0.5)]
        for key, seq in target.items()
    ]
    slope, intercept = members.length_fit(hits, target, human)
    assert abs(slope - 0.5) < 1e-6
    assert abs(intercept - 1) < 1e-6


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


def xlsx(path, sheets):
    """Write a minimal workbook. sheets maps names to rows of strings."""
    main = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    shared = sorted({cell for rows in sheets.values() for row in rows for cell in row})
    index = {cell: number for number, cell in enumerate(shared)}
    with zipfile.ZipFile(path, "w") as book:
        book.writestr(
            "xl/sharedStrings.xml",
            f'<sst xmlns="{main}">'
            + "".join(f"<si><r><t>{cell}</t></r></si>" for cell in shared)
            + "</sst>",
        )
        entries, links = [], []
        for number, (name, rows) in enumerate(sheets.items(), 1):
            entries.append(
                f'<sheet name="{name}" sheetId="{number}" r:id="rId{number}"/>'
            )
            links.append(
                f'<Relationship Id="rId{number}" Target="worksheets/sheet{number}.xml"/>'
            )
            cells = "".join(
                f'<row r="{r}">'
                + "".join(
                    f'<c r="{chr(65 + c)}{r}" t="s"><v>{index[cell]}</v></c>'
                    for c, cell in enumerate(row)
                    if cell
                )
                + "</row>"
                for r, row in enumerate(rows, 1)
            )
            book.writestr(
                f"xl/worksheets/sheet{number}.xml",
                f'<worksheet xmlns="{main}"><sheetData>{cells}</sheetData></worksheet>',
            )
        book.writestr(
            "xl/workbook.xml",
            f'<workbook xmlns="{main}" xmlns:r="{rel}"><sheets>'
            + "".join(entries)
            + "</sheets></workbook>",
        )
        book.writestr(
            "xl/_rels/workbook.xml.rels",
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/'
            'relationships">' + "".join(links) + "</Relationships>",
        )
    return path


def test_xlsx_rows(tmp_path):
    path = xlsx(tmp_path / "book.xlsx", {"S1": [["a", "", "c"], ["d"]]})
    assert members.xlsx_rows(path, "S1") == [["a", "", "c"], ["d"]]
    with pytest.raises(KeyError):
        members.xlsx_rows(path, "S2")


def test_after_header():
    rows = [["Table S4."], ["Family", "Gene"], ["uL1", "AT1G08360"]]
    assert members.after_header(rows, "Family") == [["uL1", "AT1G08360"]]
    with pytest.raises(ValueError):
        members.after_header(rows, "AGI")


@pytest.mark.parametrize(
    ("names", "found"),
    [
        ("Large ribosomal subunit protein uL1m (39S ribosomal protein L1)", ["uL1m"]),
        (
            "Small ribosomal subunit protein eS4, X isoform (40S ribosomal protein S4)",
            ["eS4"],
        ),
        (
            "Ubiquitin-ribosomal protein eS31 fusion protein [Cleaved into: Ubiquitin;"
            " Small ribosomal subunit protein eS31]",
            ["eS31", "eS31"],
        ),
        (
            "Large ribosomal subunit protein P1 (60S acidic ribosomal protein P1)",
            ["P1"],
        ),
        ("Large ribosomal subunit protein eL22-like 1", []),
        ("60S ribosomal protein L10 (Ribosomal protein L10)", []),
    ],
)
def test_ribosomal_family(names, found):
    assert members.RIBOSOMAL_FAMILY.findall(names) == found


def test_complex_members(root):
    (root / "raw" / "dbxref.tab").write_text(
        "P1\tUniProtKB\tUniProtKB ID\tYAL001C\tS000000001\t\n"
        "P2\tUniProtKB\tUniProtKB ID\tYAL002W\tS000000002\t\n"
        "P3\tUniProtKB\tUniProtKB ID\tYAL003W\tS000000003\t\n"
        "X1\tGenBank/EMBL/DDBJ\tDNA version ID\tYAL001C\tS000000001\t\n"
    )
    (root / "raw" / "cpx.tsv").write_text(
        "#Complex ac\tRecommended name\tAliases\tTaxonomy\tIdentifiers\n"
        "CPX-1\tlarge\t-\t559292\tP1(1)|URS0001_559292(1)\n"
        "CPX-2\tsmall\t-\t559292\tP2(1)|P9(1)\n"
        "CPX-3\tother\t-\t559292\tP3(1)\n"
    )
    manifest = {
        "resources": {
            "sgd_dbxref": {"url": "https://x/dbxref.tab"},
            "complex_portal_yeast": {"url": "https://x/cpx.tsv"},
        }
    }
    genes = members.complex_members(manifest, ["CPX-1", "CPX-2"])
    assert genes == {"S000000001": "CPX-1", "S000000002": "CPX-2"}
    # S000000003 is an ortholog outside the complexes. S000000002 has no
    # ortholog.
    rows = [
        ("S000000001", "HGNC:1", "5", "9", "Yes", "Yes"),
        ("S000000001", "HGNC:2", "1", "9", "No", "No"),
        ("S000000003", "HGNC:3", "9", "9", "Yes", "Yes"),
    ]
    assert members.with_complexes(rows, genes) == [
        ("S000000001", "HGNC:1", "5", "9", "Yes", "Yes", "CPX-1"),
        ("S000000001", "HGNC:2", "1", "9", "No", "No", "CPX-1"),
        ("S000000002", "", "", "", "", "", "CPX-2"),
    ]


def test_arabidopsis_genes(root):
    lan = xlsx(
        root / "raw" / "lan.xlsx",
        {
            "S4": [
                ["Table S4."],
                ["New Family Name", "New Gene Name", "AGI number"],
                ["uL1", "AthuL1A", "AT1G08360"],
                ["", "AthuL1B", "AT2G27530e"],
                ["", "pseudogene", "AT2G27535d,e"],
                ["P3", "AthP3A", "AT4G25890"],
            ],
            "S5": [
                ["Table S5."],
                ["New name", "Arabidopsis ribosomal genes", "", "New name"],
                ["uL1m", "At2g42710", "", "mL102 (rPPR5)", "At2g37230"],
            ],
        },
    )
    waltz = xlsx(
        root / "raw" / "waltz.xlsx",
        {
            "Supp Table 6": [
                ["AGI", "Length aa", "Name"],
                ["AT2G42710", "300", "uL1m"],
                ["ATMG00090", "500", "uS3m"],
            ]
        },
    )
    manifest = {
        "resources": {
            "lan2022_tables": {"url": "https://h/x", "file": lan.name},
            "waltz2019_tables": {"url": f"https://h/{waltz.name}"},
        }
    }
    assert members.arabidopsis_genes(manifest) == {
        "AT1G08360": ("uL1", "Lan2022 S4"),
        "AT2G27530": ("uL1", "Lan2022 S4"),
        "AT4G25890": ("P3", "Lan2022 S4"),
        "AT2G42710": ("uL1m", "Lan2022 S5, Waltz2019 T6"),
        "AT2G37230": ("mL102", "Lan2022 S5"),
        "ATMG00090": ("uS3m", "Waltz2019 T6"),
    }


def test_arabidopsis_members(monkeypatch):
    monkeypatch.setattr(
        members,
        "arabidopsis_genes",
        lambda manifest: {
            "AT2G42710": ("uL1m", "Lan2022 S5"),
            "AT4G25890": ("P3", "Lan2022 S4"),
            "AT1G08360": ("uL1", "Lan2022 S4"),
            "AT5G02870": ("eL4", "Lan2022 S4"),
        },
    )
    monkeypatch.setattr(
        members,
        "uniprot_families",
        lambda manifest: {
            "uL1m": {"HGNC:14275"},
            "uL1": {"HGNC:10299"},
            "eL4": {"HGNC:3", "HGNC:20"},
        },
    )
    rows = members.arabidopsis_members({}, {"HGNC:14275", "HGNC:3", "HGNC:20"})
    assert rows == [
        ("AT2G42710", "HGNC:14275", "uL1m", "Lan2022 S5"),
        ("AT5G02870", "HGNC:3", "eL4", "Lan2022 S4"),
        ("AT5G02870", "HGNC:20", "eL4", "Lan2022 S4"),
    ]


def test_search_reference():
    manifest = {
        "blast": {"human": "H"},
        "references": {"R": {"categories": ["ribosomal", "mito_ribosomal"]}},
    }
    plant = {"blast_reference": "R"}
    assert members.search_reference(plant, "mito_ribosomal", manifest) == "R"
    assert members.search_reference(plant, "hemoglobin", manifest) == "H"
    assert members.search_reference({}, "ribosomal", manifest) == "H"


def test_reference_directory(tmp_path):
    directory = members.reference_directory(tmp_path / "human-db", "GCA_1.1/RefSeq-1")
    assert directory == tmp_path / "reference-db" / "GCA_1.1_RefSeq-1"


def test_reference_header():
    assert members.REFERENCE_HEADER[2:4] == ("reference_gene_id", "reference_Name")
    assert "best_reference_gene_id" in members.REFERENCE_HEADER
    assert len(members.REFERENCE_HEADER) == len(members.BLAST_HEADER)


def test_refresh_blast_searches_the_reference(root, monkeypatch):
    for bundle, genes in (("H", ["h1"]), ("R", ["r1"])):
        for category in ("ribosomal", "hemoglobin"):
            common.write_tsv(
                root / "bundles" / bundle / f"{category}.tsv",
                ("gene_id", "Name", "biotype"),
                [(gene, gene.upper(), "protein_coding") for gene in genes],
            )
    manifest = {
        "blast": {"human": "H"},
        "resources": {},
        "references": {
            "H": {"members": "hgnc", "categories": ["ribosomal", "hemoglobin"]},
            "R": {"members": "sgd", "categories": ["ribosomal"]},
            "T": {
                "members": "blast",
                "blast_reference": "R",
                "categories": ["ribosomal", "hemoglobin"],
            },
        },
    }
    searched = []

    def reciprocal(blast, group, proteins, database, *rest):
        searched.append((sorted(group), database.name))
        return [
            ("t1", "p0", next(iter(group)), "X", "90", "100", "1e-50", "200")
            + (next(iter(group)), "200", "")
        ]

    monkeypatch.setattr(members, "reciprocal", reciprocal)
    monkeypatch.setattr(members, "proteome", lambda ref: {"x": "M"})
    monkeypatch.setattr(
        members, "keyed", lambda ref: ({"p0": "M"}, {"p0": "t1"}, {"p0": "P0"})
    )
    monkeypatch.setattr(
        members.Blast, "database", lambda self, name, proteins: self.work / name
    )
    members.refresh_blast(manifest, ["ribosomal", "hemoglobin"], ["T"])
    assert searched == [(["r1"], "reference0"), (["h1"], "human")]
    ribosomal = (root / "blast" / "T" / "ribosomal.tsv").read_text().splitlines()
    assert ribosomal[0].split("\t")[2] == "reference_gene_id"
    assert ribosomal[1].split("\t")[:3] == ["t1", "P0", "r1"]
    hemoglobin = (root / "blast" / "T" / "hemoglobin.tsv").read_text().splitlines()
    assert hemoglobin[0].split("\t")[2] == "human_gene_id"
