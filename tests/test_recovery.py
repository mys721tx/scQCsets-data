# SPDX-License-Identifier: GPL-3.0-or-later
import math

import pytest

from lib import accuracy, members, recovery


def hit(query, subject, bits, length=100):
    return [query, subject, "90", str(length), "1e-50", str(bits)] + [
        "1",
        str(length),
        "1",
        str(length),
    ]


MANIFEST = {"blast": {"human": "HUMAN"}}


def test_arm_a_searches_human_and_arm_b_the_nearest_species():
    assert recovery.reference_of(MANIFEST, "mouse", "A") == "HUMAN"
    assert (
        recovery.reference_of(MANIFEST, "mouse", "B") == recovery.SPECIES["rat"].bundle
    )
    assert (
        recovery.reference_of(MANIFEST, "fly", "B") == recovery.SPECIES["worm"].bundle
    )
    assert recovery.reference_of(MANIFEST, "yeast", "B") == "HUMAN"
    with pytest.raises(ValueError):
        recovery.reference_of(MANIFEST, "mouse", "C")


def test_no_species_is_its_own_nearest():
    for name, species in recovery.SPECIES.items():
        assert species.nearest != name
        assert species.nearest is None or species.nearest in recovery.SPECIES


def test_settings_key_and_text_round_trip():
    settings = recovery.Settings()
    assert settings.search_key() == "e1e-5_f250_r50"
    assert recovery.settings_from(dict(settings.rows())) == settings
    assert recovery.settings_from({"near_tie": "0.8"}).near_tie == 0.8


def test_patched_sets_and_restores_the_globals():
    settings = recovery.Settings(near_tie=0.5, evalue="1e-3")
    with recovery.patched(settings, PARALOG_COVERAGE=0.0):
        assert members.NEAR_TIE == 0.5
        assert members.EVALUE == "1e-3"
        assert members.PARALOG_COVERAGE == 0.0
    assert members.NEAR_TIE == 0.9
    assert members.EVALUE == "1e-5"
    assert members.PARALOG_COVERAGE == 0.7


@pytest.mark.parametrize(
    "evidence, cause",
    [
        (recovery.Evidence(in_proteome=False, forward=False), "absent_proteome"),
        (recovery.Evidence(forward=False), "evalue"),
        (recovery.Evidence(forward=False, forward_capped=True), "forward_cap"),
        (recovery.Evidence(recovered="tie", plastid=True), "tie"),
        (recovery.Evidence(plastid=True, reverse_member=50), "plastid"),
        (recovery.Evidence(), "reverse_evalue"),
        (recovery.Evidence(reverse_capped=True), "reverse_cap"),
        (recovery.Evidence(reverse_member=95, reverse_top=100), "near_tie"),
        (recovery.Evidence(reverse_member=50, reverse_top=100), "outscored"),
        (
            recovery.Evidence(reverse_member=100, reverse_top=100, top_is_member=True),
            "other",
        ),
    ],
)
def test_miss_cause(evidence, cause):
    assert recovery.miss_cause(evidence, 0.9) == cause


@pytest.mark.parametrize(
    "extra, cause",
    [
        (recovery.Extra(listed=True, other_category="mito"), "list_noncoding"),
        (recovery.Extra(other_category="mito_ribosomal"), "other_category"),
        (recovery.Extra(single_exon=True, siblings=(1, 5)), "retrocopy"),
        (recovery.Extra(single_exon=True, siblings=(1,)), "extra_copy"),
        (recovery.Extra(siblings=(5,)), "extra_copy"),
        (recovery.Extra(has_source=False), "no_source_id"),
        (recovery.Extra(), "uncurated_ortholog"),
    ],
)
def test_false_cause(extra, cause):
    assert recovery.false_cause(extra) == cause


def test_scores():
    scores = recovery.Scores(tp=8, fp=2, fn=8)
    assert scores.precision == 0.8
    assert scores.recall == 0.5
    assert scores.f1 == pytest.approx(2 * 0.8 * 0.5 / 1.3)
    empty = recovery.Scores(0, 0, 0)
    assert (empty.precision, empty.recall, empty.f1) == (None, None, None)
    assert recovery.fraction(None) == ""
    assert recovery.fraction(0.5) == "0.5000"


def test_unmapped_tells_a_missing_id_from_an_unlisted_one():
    truth = {"S1": {"HGNC:1"}, "S2": {"HGNC:2"}, "S3": {"HGNC:3"}, "S4": set()}
    rows = recovery.unmapped(truth, {"S1"}, {"S1", "S2"}, None)
    assert [(row[0], row[1], row[2]) for row in rows] == [
        ("unmapped", "unlisted", "S2"),
        ("unmapped", "id_mapping", "S3"),
        ("unmapped", "id_mapping", "S4"),
    ]


def test_unmapped_keeps_to_the_scope_but_keeps_complex_members():
    truth = {"S1": {"HGNC:1"}, "S2": {"HGNC:2"}, "S4": set()}
    rows = recovery.unmapped(truth, set(), set(), {"S1"})
    assert [row[2] for row in rows] == ["S1", "S4"]


def test_summarize_counts_each_arm_and_cause():
    base = ("mouse", "B1")
    rows = [
        base + ("A", "H", "ribosomal", "tp", "", "g1"),
        base + ("A", "H", "ribosomal", "fp", "retrocopy", "g2"),
        base + ("A", "H", "ribosomal", "fn", "evalue", "g3"),
        base + ("A", "H", "ribosomal", "unmapped", "id_mapping", "S9"),
        base + ("B", "R", "ribosomal", "tp", "", "g1"),
        base + ("B", "R", "ribosomal", "tp", "", "g3"),
    ]
    summary, causes = recovery.summarize(rows)
    assert summary == [
        ("mouse", "B1", "ribosomal", "A", "H", 2, 2, 1, 1, 1, 1)
        + ("0.5000", "0.5000", "0.5000"),
        ("mouse", "B1", "ribosomal", "B", "R", 2, 2, 2, 0, 0, 0)
        + ("1.0000", "1.0000", "1.0000"),
    ]
    assert ("mouse", "ribosomal", "A", "fp", "retrocopy", 1) in causes
    assert len(causes) == 3


def test_gene_table_round_trip(tmp_path):
    path = tmp_path / "genes.tsv.gz"
    accuracy.write_hits(
        path, [recovery.GENE_TABLE, ["g1", "Rpl1", "protein_coding", "MGI:1", "2", "4"]]
    )
    assert recovery.read_genes(path) == {
        "g1": {
            "Name": "Rpl1",
            "biotype": "protein_coding",
            "source_id": "MGI:1",
            "proteins": 2,
            "cds_exons": 4,
        }
    }


def recorded(tmp_path, forward, reverse, rivals=()):
    accuracy.write_hits(tmp_path / "forward-ribosomal.tsv.gz", forward)
    keys = sorted({row[1] for row in forward})
    return recovery.Recorded(
        tmp_path,
        {key: accuracy.Length(100) for key in keys},
        {key: "g" + key[1:] for key in keys},
        {key: "P" + key[1:] for key in keys},
        list(reverse),
        list(rivals),
        ["ribosomal"],
    )


def test_score_category_gives_each_gene_a_cause(tmp_path):
    # T1 is a true ortholog. T2 hits a non-member best. T5 is a
    # single-exon copy of the H1 family outside the truth. T6 ties H1
    # with an unrelated protein. g3 has a protein that no member hits.
    # g4 has no protein.
    forward = [hit("H1", key, 200) for key in ("T1", "T2", "T5", "T6")]
    reverse = [
        hit("T1", "H1", 200),
        hit("T2", "H9", 300),
        hit("T2", "H1", 200),
        hit("T5", "H1", 150),
        hit("T6", "H1", 120),
        hit("T6", "H8", 120),
    ]
    data = recorded(tmp_path, forward, reverse)
    truth = {
        "g1": ("Rpl1", "protein_coding"),
        "g2": ("Rpl1b", "protein_coding"),
        "g3": ("Rpl3", "protein_coding"),
        "g4": ("Rpl4", "protein_coding"),
        "g6": ("Rpl6", "protein_coding"),
        "g7": ("Rpl7-ps", "pseudogene"),
    }
    genes = {
        "g1": {"Name": "Rpl1", "proteins": 1, "cds_exons": 4, "source_id": "S1"},
        "g2": {"Name": "Rpl1b", "proteins": 1, "cds_exons": 4, "source_id": "S2"},
        "g3": {"Name": "Rpl3", "proteins": 1, "cds_exons": 3, "source_id": "S3"},
        "g4": {"Name": "Rpl4", "proteins": 0, "cds_exons": 0, "source_id": "S4"},
        "g5": {"Name": "Gm5", "proteins": 1, "cds_exons": 1, "source_id": "S5"},
        "g6": {"Name": "Rpl6", "proteins": 1, "cds_exons": 2, "source_id": "S6"},
    }
    rows = recovery.score_category(
        "ribosomal",
        data,
        truth,
        {"mito": set()},
        genes,
        {"H1": "RPL1", "H2": "RPL2"},
        {"H1": {"HGNC:1"}, "H2": {"HGNC:2"}},
        {"g1": {"HGNC:1"}, "g2": {"HGNC:1"}, "g3": {"HGNC:3"}},
        {"H9": "OTHER"},
        {"H1": "M" * 100, "H2": "M" * 100, "H8": "M" * 100, "H9": "M" * 100},
        recovery.Settings(),
    )
    found = {row[2]: (row[0], row[1]) for row in rows}
    assert found == {
        "g1": ("tp", ""),
        "g5": ("fp", "retrocopy"),
        "g2": ("fn", "outscored"),
        "g3": ("fn", "evalue"),
        "g4": ("fn", "absent_proteome"),
        "g6": ("fn", "tie"),
    }
    detail = {row[2]: row[7] for row in rows}
    assert detail["g2"] == "top=OTHER 300 vs 200"
    assert detail["g5"] == "cds_exons=1"


def test_replay_lifts_the_near_tie_rule(tmp_path):
    # T1 hits H1 within the part H1 shares with the non-member H9.
    forward = [hit("H1", "T1", 100, 50)]
    reverse = [hit("T1", "H1", 100, 50), hit("T1", "H9", 95, 50)]
    rivals = [hit("H1", "H9", 80, 50)]
    data = recorded(tmp_path, forward, reverse, rivals)
    human = {"H1": "M" * 300, "H9": "M" * 300}
    settings = recovery.Settings()
    _, kept = recovery.replay(data, "ribosomal", {"H1": "RPL1"}, human, settings)
    assert kept == {}
    _, kept = recovery.replay(
        data,
        "ribosomal",
        {"H1": "RPL1"},
        human,
        settings,
        members.Rules(tie="member"),
        NEAR_TIE=math.inf,
    )
    assert list(kept) == ["g1"]
