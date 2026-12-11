# SPDX-License-Identifier: GPL-3.0-or-later
import retro


def test_introns():
    assert retro.introns([30, 60, 90]) == [10, 30]
    assert retro.introns([300]) == []


def test_residue_map():
    # The member has an extra residue and then a gap against the reference protein.
    assert retro.residue_map(1, 5, "AB-CD", "A-XCD") == {1: 5, 3: 7, 4: 8}


def row(qaln: str, saln: str, sstart: int = 1) -> list[str]:
    send = sstart + len(saln.replace("-", "")) - 1
    return ["m", "h", "1", str(len(qaln)), str(sstart), str(send), "100", qaln, saln]


def test_classify_processed():
    # A 100-residue parent with introns at 30 and 60 against a member with none.
    parent = ("A" * 100, [90, 90, 120])
    call = retro.classify(row("A" * 100, "A" * 100), [300], parent)
    assert call == ["1.000", "1.000", 100, 2, 0, 0, "processed"]


def test_classify_partial_and_kept():
    parent = ("A" * 100, [60, 60, 60, 120])
    # The member keeps the intron at 20 and loses those at 40 and 60.
    assert retro.classify(row("A" * 100, "A" * 100), [60, 240], parent)[-1] == "partial"
    # A member with every intron of its parent is not called.
    assert retro.classify(row("A" * 100, "A" * 100), [60, 60, 60, 120], parent) is None


def test_classify_single_intron():
    # One testable intron lies at 30. The others lie within 10 residues of an end.
    parent = ("A" * 60, [15, 75, 75])
    assert retro.classify(row("A" * 60, "A" * 60), [180], parent)[-1] == "processed"
    # Below 80% coverage one lost intron is not enough.
    short = ("A" * 80, [15, 75, 150])
    assert retro.classify(row("A" * 60, "A" * 60), [180], short) is None


def test_classify_thresholds():
    parent = ("A" * 100, [90, 90, 120])
    # Identity below 50%.
    assert retro.classify(row("C" * 100, "A" * 100), [300], parent) is None
    # A parent with a single coding exon.
    assert retro.classify(row("A" * 100, "A" * 100), [300], ("A" * 100, [300])) is None
    # A 45-residue alignment passes only because it covers 90% of the parent.
    tiny = ("A" * 50, [45, 60, 45])
    assert retro.classify(row("A" * 45, "A" * 45), [135], tiny)[2] == 45


def test_lookup():
    exons = {"XP_1.1": [3], "ENSP1": [6]}
    assert retro.lookup(exons, "XP_1.1") == [3]
    assert retro.lookup(exons, "ENSP1.4") == [6]
    assert retro.lookup(exons, "XP_2.1") is None


def test_species_parents():
    family = {g: ("6125", "RPL5") for g in ("real", "copy", "tie", "single")}
    best = {
        "real": ("A" * 297, [30] * 8),
        "copy": ("A" * 297, [891]),
        "tie": ("A" * 320, [30] * 8),
        "single": ("A" * 297, [891]),
    }
    score = {"real": 600.0, "copy": 610.0, "tie": 590.0, "single": 500.0}
    # The most coding exons win over a higher score.
    assert retro.species_parents(best, family, score) == {"6125": "real"}
    # A tie in exons goes to the higher score.
    score["tie"] = 605.0
    assert retro.species_parents(best, family, score) == {"6125": "tie"}
    # A family with only one-exon members has no parent.
    assert retro.species_parents({"copy": best["copy"]}, family, score) == {}


def test_measure_length():
    parent = ("A" * 200, [90, 90, 120, 300])
    # A full copy of a 100-residue protein covers half of a 200-residue model.
    measures = retro.measure(row("A" * 100, "A" * 100), [300], parent)
    assert measures[1] == 0.5
    # Against the 100-residue reference protein it covers all of it.
    assert retro.measure(row("A" * 100, "A" * 100), [300], parent, 100)[1] == 1.0
