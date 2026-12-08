# SPDX-License-Identifier: GPL-3.0-or-later
"""Find the RefSeq and Ensembl annotations that references/ lacks.

The NCBI Datasets API lists every current RefSeq annotation of each
taxon under track in references.yaml. The Ensembl REST API gives the
twin of each.

A missing bundle ID means a new genome, a new RefSeq annotation release,
or a new Ensembl release.

NCBI E-utilities give the RefSeq mitochondrial genomes of each taxon.
Each gets a bundle of its own.

The output has one RefSeq accession for each line. add.py takes it.

--json writes the accessions and the missing bundle IDs as JSON instead.

examples:
  uv run scripts/discover.py
  uv run scripts/discover.py | xargs uv run scripts/add.py
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import add  # noqa: E402
import common  # noqa: E402

TAXON = (
    "{}/genome/taxon/{}/dataset_report?filters.assembly_source=refseq"
    "&filters.has_annotation=true&filters.assembly_version=current&page_size=100"
)


def annotations(taxid: int) -> list[dict]:
    """Return the reports of the current RefSeq annotations of a taxon."""
    reports, token = [], None
    while True:
        url = TAXON.format(add.DATASETS, taxid)
        if token:
            url += f"&page_token={token}"
        page = add.get_json(url)
        reports += page.get("reports", [])
        if not (token := page.get("next_page_token")):
            return reports


def ensembl_bundle(report: dict) -> str | None:
    """Return the bundle ID of the Ensembl twin of an assembly."""
    genbank = report.get("paired_accession")
    genome = genbank and add.ensembl_genome(report["organism"]["tax_id"], genbank)
    if not genome:
        return None
    division = genome["division"]
    if division == "EnsemblVertebrates":
        release = add.get_json(f"{add.ENSEMBL_REST}/info/data")["releases"][0]
        source = "Ensembl"
    else:
        release = add.get_json(f"{add.ENSEMBL_REST}/info/eg_version")["version"]
        source = division
    # An Ensembl assembly with the sequences of the RefSeq pair shares its folder.
    home = genome["assembly_accession"]
    if home != genbank and add.same_sequences(
        add.genbank_report(home)["url"], add.genbank_report(genbank)["url"]
    ):
        home = genbank
    return f"{home}/{source}-{release}"


def missing(manifest: dict) -> list[tuple[str, list[str]]]:
    """Return each accession with the bundle IDs references/ lacks."""
    labels = manifest.get("release_labels") or {}
    known = set(manifest["references"])
    found = []
    for taxid in manifest.get("track") or []:
        for report in annotations(taxid):
            accession = report["accession"]
            label = add.release_label(report["annotation_info"], labels)
            bundles = [add.refseq_bundle(report, label), ensembl_bundle(report)]
            if lacking := [b for b in bundles if b and b not in known]:
                found.append((accession, lacking))
        for accession in add.mito_records(taxid):
            if (bundle := add.mito_bundle(accession)) not in known:
                found.append((accession, [bundle]))
    return found


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("--json", action="store_true", help="Write JSON.")
    args = cli.parse_args()
    found = missing(common.load_manifest())
    if args.json:
        print(json.dumps([{"accession": a, "bundles": b} for a, b in found]))
    else:
        for accession, _ in found:
            print(accession)
    for accession, bundles in found:
        print(f"{accession}: {', '.join(bundles)}", file=sys.stderr)


if __name__ == "__main__":
    main()
