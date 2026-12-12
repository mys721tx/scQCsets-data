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
