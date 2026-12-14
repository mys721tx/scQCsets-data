# SPDX-License-Identifier: GPL-3.0-or-later
import pytest

from lib import benchmark

# The loader that reads raw/. The fixture puts a few approved symbols in
# its place. The other tests then run without raw/.
LOAD_HGNC = benchmark.hgnc_symbols
HGNC = frozenset({"UNK", "KIAA0825", "C9orf72", "CXorf38", "TP53", "RPL3"})
HGNC_LOWER = frozenset(symbol.lower() for symbol in HGNC)


@pytest.fixture(autouse=True)
def hgnc(monkeypatch):
    monkeypatch.setattr(benchmark, "hgnc_symbols", lambda: HGNC)
    monkeypatch.setattr(benchmark, "hgnc_lower", lambda: HGNC_LOWER)


def test_hgnc_symbols(tmp_path, monkeypatch):
    path = tmp_path / "hgnc_complete_set.txt"
    path.write_text(
        "hgnc_id\tsymbol\tname\tstatus\n"
        "HGNC:29369\tUNK\tunk zinc finger\tApproved\n"
        "HGNC:1\tOLD1\told symbol\tEntry Withdrawn\n"
    )
    entry = {"url": "https://example.org/hgnc_complete_set.txt", "file": str(path)}
    monkeypatch.setattr(
        benchmark, "load_manifest", lambda: {"resources": {"hgnc_complete_set": entry}}
    )
    LOAD_HGNC.cache_clear()
    try:
        assert LOAD_HGNC() == {"UNK"}
    finally:
        LOAD_HGNC.cache_clear()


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
    assert benchmark.named("1", "mapk12 (provisional)")
    assert not benchmark.named("1", "hypothetical protein")
    assert not benchmark.named("1", "lncRNA:CR46535")
    assert benchmark.named("1", "KIAA0825")
    assert benchmark.named("1", "UNK")
    assert not benchmark.named("1", "unk")
    assert not benchmark.named("1", "tRNA")
    assert not benchmark.named("1", "ncRNA")


def test_name_kind():
    kinds = {
        "": "empty",
        "LOC100739087": "loc",
        "LOC93463": "loc",
        "LOC1": "uppercase",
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
        "5S_rRNA": "trna_rrna",
        # Placeholders, FlyBase IDs, and Rfam families.
        "tRNA": "placeholder",
        "trnA": "trna_rrna",
        "ncRNA": "placeholder",
        "unk": "placeholder",
        "Unk": "placeholder",
        # Approved HGNC symbols are usable in any case. unk and Unk stay
        # placeholders.
        "UNK": "hgnc_symbol",
        "KIAA0825": "hgnc_symbol",
        "C9orf72": "hgnc_symbol",
        "c9orf72": "hgnc_symbol",
        "C9ORF72": "hgnc_symbol",
        "kiaa0825": "lowercase",
        "TP53": "uppercase",
        "c18h3orf33": "clone_or_orf",
        "KIAA9999": "systematic_id",
        # IDs, clone names, and locus tags that look like names.
        "5.8SrRNA-Psi:CR45863": "systematic_id",
        "5SrRNA-Psi:CR33416": "systematic_id",
        "SPOM_SPNCRNA.2000": "systematic_id",
        "LmjF27.1470": "systematic_id",
        "RP11-400G3.5": "clone_or_orf",
        "CTC-575C13.4": "clone_or_orf",
        "GS1-600G8.3": "clone_or_orf",
        "LL22NC01-81G9.3": "clone_or_orf",
        "POX_rRNA045": "locus_tag",
        "ColSpa_rRNA_065": "locus_tag",
        "CXHXorf38": "clone_or_orf",
        "cunhxorf58": "clone_or_orf",
        "CXorf38": "hgnc_symbol",
        "DKFZp451B082": "clone_or_orf",
        "M5C1000I18Rik": "clone_or_orf",
        "SPAC11E3.02c": "systematic_id",
        "SPCC306.02c_2": "systematic_id",
        "D7Ertd443e": "systematic_id",
        "Dlx5": "capitalized",
        "D2hgdh": "capitalized",
        "LinJ_27_rRNA1": "locus_tag",
        "SSU_rRNA_eukarya": "trna_rrna",
        "5_8S_rRNA": "trna_rrna",
        "hypothetical protein": "placeholder",
        "unknown transcript": "placeholder",
        "Y_RNA": "irregular",
        "5SrRNA:CR33452": "systematic_id",
        "lncRNA:CR46535": "systematic_id",
        "snosnR60_Z15": "rna_family",
        "snoZ279_R105_R108": "rna_family",
        "sno_ZL1": "rna_family",
        "SNORD53_SNORD92": "rna_family",
        "ACEA_U3": "rna_family",
        "Hammerhead_HH9": "rna_family",
        "SOX2OT_exon1": "rna_family",
        "MIAT_exon5_1": "rna_family",
        "ZEB2_AS1_1": "rna_family",
        "Tb09_snoRNA_0127": "locus_tag",
        "snoU13": "mixed_case",
        "unc-5": "worm_style",
        "Unc5": "capitalized",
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
    assert (
        benchmark.list_group("ribosomal", "literal", "1", "LOC100739087") == "unnamed"
    )
    assert benchmark.list_group("ribosomal", "literal", "1", "Rpl3") == "case"
    assert benchmark.list_group("ribosomal", "insensitive", "1", "FAU") == "other"
