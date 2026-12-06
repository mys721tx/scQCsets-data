# SPDX-License-Identifier: GPL-3.0-or-later
import update


def test_pending_takes_mito_records(root, monkeypatch):
    report = {
        "accession": "GCF_1.1",
        "paired_accession": None,
        "organism": {"tax_id": 9365},
        "annotation_info": {"name": "GCF_1.1-RS_2026_01"},
    }
    monkeypatch.setattr(update.discover, "annotations", lambda taxid: [report])
    monkeypatch.setattr(update.discover, "ensembl_bundle", lambda report: None)
    monkeypatch.setattr(
        update.discover.add, "mito_records", lambda taxid: ["NC_1.1", "NC_2.1"]
    )
    (root / "bundles" / "NC_1.1__RefSeq-mito").mkdir(parents=True)
    manifest = {"references": {"NC_1.1__RefSeq-mito": {}}}
    assert update.pending("9365", manifest) == {
        "GCF_1.1": ["GCF_1.1__RefSeq-RS_2026_01"],
        "NC_2.1": ["NC_2.1__RefSeq-mito"],
    }
