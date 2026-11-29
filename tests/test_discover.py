# SPDX-License-Identifier: GPL-3.0-or-later
import json

import add
import discover


def report(accession, name, taxid=7955, paired="GCA_1.1"):
    return {
        "accession": accession,
        "paired_accession": paired,
        "organism": {"tax_id": taxid},
        "annotation_info": {"name": name},
    }


def test_missing(monkeypatch):
    pages = {
        discover.TAXON.format(add.DATASETS, 7955): {
            "reports": [report("GCF_1.1", "GCF_1.1-RS_2026_08")],
            "next_page_token": "two",
        },
        discover.TAXON.format(add.DATASETS, 7955)
        + "&page_token=two": {
            "reports": [
                report(
                    "GCF_2.1", "Annotation submitted by TAIR and Araport", paired=None
                )
            ]
        },
        f"{add.ENSEMBL_REST}/info/genomes/taxonomy/7955": [
            {"division": "EnsemblVertebrates", "assembly_accession": "GCA_1.1"}
        ],
        f"{add.ENSEMBL_REST}/info/data": {"releases": [117]},
    }
    monkeypatch.setattr(add, "get", lambda url: json.dumps(pages[url]).encode())
    manifest = {
        "track": [7955],
        "release_labels": {"Annotation submitted by TAIR and Araport": "Araport11"},
        "references": {
            "GCF_1.1__RefSeq-RS_2026_08": {},
            "GCA_1.1__Ensembl-116": {},
            "GCF_2.1__RefSeq-Araport11": {},
        },
    }
    assert discover.missing(manifest) == [("GCF_1.1", ["GCA_1.1__Ensembl-117"])]
