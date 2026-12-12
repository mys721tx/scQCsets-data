# SPDX-License-Identifier: GPL-3.0-or-later
from lib import benchmark


def test_matches():
    assert benchmark.matches("mito", "literal", "MT-ND1")
    assert not benchmark.matches("mito", "literal", "mt-Nd1")
    assert benchmark.matches("mito", "insensitive", "mt-Nd1")
    assert not benchmark.matches("hemoglobin", "literal", "HBP1")
    assert benchmark.matches("hemoglobin", "literal", "HBEGF")


def test_named():
    assert benchmark.named("6122", "RPL3")
    assert not benchmark.named("6122", "")
    assert not benchmark.named("6122", "6122")
    assert not benchmark.named("100739087", "LOC100739087")
    assert not benchmark.named("AT1G01100", "AT1G01100")
    assert not benchmark.named("2896593", "KLLA0_A05700g")
    assert benchmark.named("2539364", "rpl4102")
    assert benchmark.named("1", "trnC(gca)")
    assert benchmark.named("1", "Nad4L_1")
    assert not benchmark.named("1", "KEG42_t22")
    assert not benchmark.named("1", "CNBC2630")
    assert not benchmark.named("1", "orf116-a")
    assert not benchmark.named("1", "zgc:114188")
    assert not benchmark.named("1", "MGC7604")
    assert not benchmark.named("1", "mapk12 (provisional)")


def test_name_kind():
    kinds = {
        "": "empty",
        "LOC100739087": "loc",
        "VCUG_00003": "locus_tag",
        "KNAG0A03030": "systematic_id",
        "C1orf43": "clone_or_orf",
        "tRNA-Ser": "trna_rrna",
        "RPL7_2": "copy_suffix",
        "MT-ND4": "mt_prefix",
        "Cbr-rpl-4": "species_prefix",
        "rpl-15": "worm_style",
        "RPL13A": "uppercase",
        "Rpl13a": "capitalized",
        "rpl9.L": "lowercase",
        "RpL13A": "mixed_case",
        "mapk12 (provisional)": "free_text",
        "14-3-3ε": "irregular",
        # IDs and placeholders that look like symbols.
        "AAIO29_mgp1": "locus_tag",
        "PAS_chr2-1_0683": "locus_tag",
        "unm_sa911": "clone_or_orf",
        "1110002E22Rik": "clone_or_orf",
        "c9_10h17orf75.L": "clone_or_orf",
        "CG10005": "systematic_id",
        "CNBC1930": "systematic_id",
        "B0001.4": "systematic_id",
        "Tb927.2.4890": "systematic_id",
        "CaalfMt44": "systematic_id",
        # Symbols that look like IDs or RNA names.
        "TIF4631": "uppercase",
        "LINC00261": "uppercase",
        "Olfr1289": "capitalized",
        "EMB3126": "uppercase",
        "Carnmt1": "capitalized",
        "hbae1.1.L": "lowercase",
        "TRNT1": "uppercase",
        "TNRC6A": "uppercase",
        "LRRN2": "uppercase",
        "rrn3": "lowercase",
        "trnau1ap": "lowercase",
        "APOBEC3A_B": "irregular",
        "cd80/86": "irregular",
        # RNA names.
        "trnfM": "trna_rrna",
        "trnav-uac": "trna_rrna",
        "Trnam-cau": "trna_rrna",
        "TRNAD-GUC": "trna_rrna",
        "Trnal-uaa1": "trna_rrna",
        "Trnad-guc-2": "trna_rrna",
        "trnastop-uca": "trna_rrna",
        "TRN-GTT5-1": "trna_rrna",
        "n-TEttc1": "trna_rrna",
        "n-R5s209": "trna_rrna",
        "F56C11.t1": "trna_rrna",
        "5SrRNA:CR33452": "trna_rrna",
        "TRD-AS1": "uppercase",
        "rrn16": "trna_rrna",
        "12S rRNA": "trna_rrna",
        "21S_RRNA": "trna_rrna",
    }
    for name, kind in kinds.items():
        assert benchmark.name_kind("1", name) == kind, name
    assert benchmark.name_kind("AT1G01100", "AT1G01100") == "gene_id"


def test_regex_group():
    group = benchmark.regex_group
    assert group("RPS14", True) == "organelle"
    assert group("RPL13AP17", False) == "pseudogene_name"
    assert group("Rpl13a-ps1", False) == "pseudogene_name"
    assert group("RPLP0", False) == "other"
    assert group("RPL30-AS1", False) == "antisense"
    assert group("rpl20-antisense-1", False) == "antisense"
    assert group("RPL17-C18orf32", False) == "readthrough"
    assert group("RPL12-A", False) == "other"
    assert group("RPS6KA1", False) == "kinase"
    assert group("Rpl35rt", False) == "like"
    assert group("Rpl27l2", False) == "like"
    assert group("HBEGF", False) == "other"


def test_list_group():
    assert benchmark.list_group("ribosomal", "literal", "1", "LOC1") == "unnamed"
    assert benchmark.list_group("ribosomal", "literal", "1", "Rpl3") == "case"
    assert benchmark.list_group("ribosomal", "insensitive", "1", "FAU") == "other"
