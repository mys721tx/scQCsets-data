# SPDX-License-Identifier: GPL-3.0-or-later
import re

import pytest

import build
import common
from conftest import gff, write_gz

# The members table of the real references.yaml.
MEMBERS = common.load_manifest()["members"]

REPORT = (
    "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tLocation\tGenBank-Accn"
    "\tRelationship\tRefSeq-Accn\tAssembly-Unit\n"
    "Chr1\tassembled-molecule\t1\tChromosome\tCM1.1\t=\tNC_1.1\tPrimary\n"
    "MT\tassembled-molecule\tMT\tMitochondrion\tCM9.1\t=\tNC_9.1\tnon-nuclear\n"
    "HSCHR1_ALT\talt-scaffold\t1\tChromosome\tKI1.1\t=\tNW_1.1\tALT_1\n"
)


def files(name):
    return {
        "annotation": {"url": f"https://h/{name}.gff3.gz"},
        "assembly_report": {"url": "https://h/report.txt"},
    }


def snapshot(root, directory, category, header, ids):
    path = root / directory / f"{category}.tsv"
    common.write_tsv(path, (header, "x"), [(gene, "") for gene in ids])


def manifest(references):
    return {"references": references, "members": MEMBERS}


def lines(path):
    return path.read_text().splitlines()


def test_gff3_gene_sources():
    ensembl = "ID=gene:ENSG1;Name=HBB;biotype=protein_coding;gene_id=ENSG1"
    refseq = "ID=gene-HBB;Dbxref=GeneID:3043,HGNC:HGNC:4827;Name=HBB;gene_biotype=protein_coding"
    assert build.gff3_gene(ensembl, False) == ("ENSG1", "HBB", "protein_coding")
    assert build.gff3_gene(refseq, False) == ("3043", "HBB", "protein_coding")
    assert build.gff3_gene("ID=gene:KH.C1.1;Name=x", True) == ("KH.C1.1", "x", "")
    assert build.gff3_gene("ID=gene:KH.C1.1", False)[0] == ""
    escaped = "ID=gene:AT5G13550;Name=SULTR4%3B1;biotype=protein_coding"
    assert build.gff3_gene(escaped, False)[1] == "SULTR4;1"


def test_primary_seqids(root):
    (root / "raw" / "report.txt").write_text(REPORT)
    names = build.primary_seqids(root / "raw" / "report.txt")
    assert {"Chr1", "CM1.1", "NC_1.1", "1", "MT"} <= names
    assert not {"HSCHR1_ALT", "KI1.1", "NW_1.1"} & names


@pytest.mark.parametrize(
    ("source", "text", "found"),
    [
        ("hgnc", "Dbxref=GeneID:1,HGNC:HGNC:4827", "HGNC:4827"),
        ("mgi", "Acc:MGI:96021]", "MGI:96021"),
        ("zfin", "Acc:ZDB-GENE-990415-1]", "ZDB-GENE-990415-1"),
        ("flybase", "gene_id=FBgn0000001", "FBgn0000001"),
        ("wormbase", "WormBase:WBGene00000001", "WBGene00000001"),
        ("sgd", "SGD:S000002142", "S000002142"),
        ("rgd", "RGD:735105", "735105"),
        ("rgd", "[Source:RGD Symbol%3BAcc:2783]", "2783"),
        ("xenbase", "Acc:XB-GENE-974206]", "XB-GENE-974206"),
        ("arabidopsis", "ID=gene-AT1G01100;Dbxref=TAIR:AT1G01100", "AT1G01100"),
        ("arabidopsis", "ID=gene:ATMG00090;gene_id=ATMG00090", "ATMG00090"),
    ],
)
def test_member_patterns(source, text, found):
    assert re.search(MEMBERS[source]["pattern"], text).group() == found


def test_alliance_sources():
    alliance = sorted(name for name, s in MEMBERS.items() if s.get("alliance"))
    assert alliance == ["flybase", "rgd", "sgd", "wormbase", "xenbase", "zfin"]


def test_build_refseq(root):
    (root / "raw" / "report.txt").write_text(REPORT)
    write_gz(
        root / "raw" / "refseq.gff3.gz",
        gff(
            (
                "NC_1.1",
                "RefSeq",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene-HBB;Dbxref=GeneID:1,HGNC:HGNC:4827;Name=HBB;gene_biotype=protein_coding",
            ),
            (
                "NW_1.1",
                "RefSeq",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene-HBB-alt;Dbxref=GeneID:2,HGNC:HGNC:4827;Name=HBB;gene_biotype=protein_coding",
            ),
            (
                "NC_1.1",
                "RefSeq",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene-HBD;Dbxref=GeneID:3;Name=HBD;gene_biotype=protein_coding",
            ),
            (
                "NC_1.1",
                "RefSeq",
                "CDS",
                1,
                9,
                ".",
                "+",
                "0",
                "ID=cds-1;Dbxref=GeneID:3,HGNC:HGNC:4829",
            ),
            (
                "NC_9.1",
                "RefSeq",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene-COX1;Dbxref=GeneID:10;Name=COX1;gene_biotype=protein_coding",
            ),
        ),
    )
    snapshot(root, "hgnc", "hemoglobin", "hgnc_id", ["HGNC:4827", "HGNC:4829"])
    ref = {"members": "hgnc", "mito": "NC_9.1", "categories": ["mito", "hemoglobin"]}
    ref["files"] = files("refseq")
    build.build("B", manifest({"B": ref}), root / "out")
    assert lines(root / "out/B/hemoglobin.tsv") == [
        "gene_id\tName\tbiotype",
        "1\tHBB\tprotein_coding",
        "3\tHBD\tprotein_coding",
    ]
    assert lines(root / "out/B/mito.tsv")[1:] == ["10\tCOX1\tprotein_coding"]


def test_build_ensembl_bridge(root):
    (root / "raw" / "report.txt").write_text(REPORT)
    write_gz(
        root / "raw" / "refseq.gff3.gz",
        gff(
            (
                "NC_1.1",
                "RefSeq",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene-rpl12;Dbxref=GeneID:493246,Xenbase:XB-GENE-1008855;Name=rpl12",
            )
        ),
    )
    write_gz(
        root / "raw" / "ensembl.gff3.gz",
        gff(
            (
                "1",
                "ens",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene:E1;Name=rpl12;biotype=protein_coding;description=L12 "
                "[Source:NCBI gene (formerly Entrezgene)%3BAcc:493246];gene_id=E1",
            ),
            (
                "1",
                "ens",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                "ID=gene:E2;Name=rpl10a;biotype=protein_coding;description=L10a "
                "[Source:Xenbase%3BAcc:XB-GENE-974206];gene_id=E2",
            ),
        ),
    )
    snapshot(
        root,
        "xenbase",
        "ribosomal",
        "xenbase_id",
        ["XB-GENE-1008855", "XB-GENE-974206"],
    )
    refseq = {
        "members": "xenbase",
        "categories": ["ribosomal"],
        "files": files("refseq"),
    }
    ensembl = {
        "members": "xenbase",
        "categories": ["ribosomal"],
        "files": files("ensembl"),
    }
    ensembl["xref_bridge"] = "R"
    build.build("E", manifest({"R": refseq, "E": ensembl}), root / "out")
    assert [row.split("\t")[0] for row in lines(root / "out/E/ribosomal.tsv")[1:]] == [
        "E1",
        "E2",
    ]


def test_build_gtf_blast(root):
    gtf = (
        'KhC1\tghost\texon\t1\t9\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";\n'
        'KhC1\tghost\tCDS\t1\t9\t.\t+\t0\tgene_id "G1"; gene_name "rpl3"; '
        'gene_biotype "protein_coding";\n'
    )
    write_gz(root / "raw" / "ghost.gff3.gz", gtf)
    common.write_tsv(root / "blast/G/ribosomal.tsv", ("gene_id",), [("G1",)])
    ref = {"members": "blast", "categories": ["ribosomal"], "files": files("ghost")}
    build.build("G", manifest({"G": ref}), root / "out")
    assert lines(root / "out/G/ribosomal.tsv")[1:] == ["G1\trpl3\tprotein_coding"]


def test_build_ghost_gff2(root):
    """A GFF2 gene comes from the transcripts of its mRNA lines."""
    gff2 = (
        "KhC2\tkh2010\tmRNA\t1\t9\t.\t-\t.\t"
        'Target KH2010:KH.C2.208.v2.A.SL4-1 1 9;Note "ORF:[1..9]"\n'
        "KhC2\tkh2010\tCDS\t1\t9\t.\t-\t.\tTarget KH2010:KH.C2.208.v2.A.SL4-1 1 9\n"
        "KhC2\tkh2010\tmRNA\t1\t9\t.\t-\t.\tTarget KH2010:KH.C2.208.v3.A.SL1-1 1 9\n"
        "KhL9\tkh\tmRNA\t1\t9\t.\t-\t.\t"
        "Target KH:KH.L9.22.v1.A.SL1-1 1 9;Gene KH.L9.22\n"
    )
    write_gz(root / "raw" / "ghost.gff3.gz", gff2)
    common.write_tsv(
        root / "blast/G/ribosomal.tsv", ("gene_id",), [("KH.C2.208",), ("KH.L9.22",)]
    )
    ref = {"members": "blast", "categories": ["ribosomal"], "files": files("ghost")}
    build.build("G", manifest({"G": ref}), root / "out")
    assert lines(root / "out/G/ribosomal.tsv")[1:] == ["KH.C2.208\t\t", "KH.L9.22\t\t"]
    assert build.target_gene("CDS", "Target KH:KH.L9.22.v1.A.SL1-1 1 9") == ""
    assert build.target_gene("mRNA", "ID=x;Target=y") == ""


def test_build_needs_mito_sequence(root):
    ref = {"members": "blast", "mito": None, "categories": ["mito"], "files": {}}
    with pytest.raises(SystemExit, match="no mito sequence"):
        build.build("B", manifest({"B": ref}), root / "out")


def test_build_mito_record(root):
    text = "##gff-version 3\n" + gff(
        ["NC_5.1", "RefSeq", "region", 1, 99, ".", "+", ".", "ID=NC_5.1:1..99"],
        [
            "NC_5.1",
            "RefSeq",
            "gene",
            1,
            9,
            ".",
            "+",
            ".",
            "ID=gene-ND1;Dbxref=GeneID:11;Name=ND1;gene_biotype=protein_coding",
        ],
        [
            "NC_5.1",
            "RefSeq",
            "CDS",
            1,
            9,
            ".",
            "+",
            "0",
            "ID=cds-1;Parent=gene-ND1;Dbxref=GeneID:11",
        ],
        [
            "NC_5.1",
            "RefSeq",
            "gene",
            10,
            20,
            ".",
            "+",
            ".",
            "ID=gene-trnF;Dbxref=GeneID:12;Name=trnF;gene_biotype=tRNA",
        ],
    )
    (root / "raw" / "NC_5.1.gff3").write_text(text)
    ref = {
        "members": None,
        "mito": "NC_5.1",
        "categories": ["mito"],
        "files": {
            "annotation": {
                "url": "https://h/efetch.fcgi?id=NC_5.1",
                "file": "NC_5.1.gff3",
            }
        },
    }
    build.build("NC_5.1/RefSeq", manifest({"NC_5.1/RefSeq": ref}), root)
    assert lines(root / "NC_5.1/RefSeq/mito.tsv")[1:] == [
        "11\tND1\tprotein_coding",
        "12\ttrnF\ttRNA",
    ]


def test_build_counts_an_organelle_the_report_leaves_out(root):
    report = "".join(REPORT.splitlines(keepends=True)[:2])
    (root / "raw" / "report.txt").write_text(report)
    attributes = "ID=gene:{0};Name={1};biotype=protein_coding;gene_id={0}"
    write_gz(
        root / "raw" / "ensembl.gff3.gz",
        gff(
            (
                "1",
                "a",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                attributes.format("AT1G01100", "P1"),
            ),
            (
                "Mt",
                "a",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                attributes.format("ATMG00090", "rps3"),
            ),
            (
                "Un",
                "a",
                "gene",
                1,
                9,
                ".",
                "+",
                ".",
                attributes.format("AT9G99999", "x"),
            ),
        ),
    )
    snapshot(
        root, "arabidopsis", "ribosomal", "agi", ["AT1G01100", "ATMG00090", "AT9G99999"]
    )
    ref = {"members": "arabidopsis", "mito": "Mt", "categories": ["ribosomal"]}
    ref["files"] = files("ensembl")
    build.build("B", manifest({"B": ref}), root / "out")
    assert lines(root / "out/B/ribosomal.tsv")[1:] == [
        "AT1G01100\tP1\tprotein_coding",
        "ATMG00090\trps3\tprotein_coding",
    ]
