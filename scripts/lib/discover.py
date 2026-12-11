# SPDX-License-Identifier: GPL-3.0-or-later
"""Find the RefSeq annotations and Ensembl twins that are not yet built.

scripts/discover.py and scripts/update.py describe how each uses them.
"""

from . import add, common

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


def pending(target: str, manifest: dict) -> dict[str, list[str]]:
    """Return the accessions of a target with their unfinished bundles.

    A bundle is unfinished when references/ lacks it or bundles/ has no
    lists for it. A run that stopped early then resumes.
    """
    if target.startswith("GCF_"):
        reports = [add.dataset_report(target)]
        taxid = reports[0]["organism"]["tax_id"]
    else:
        reports = annotations(int(target))
        taxid = int(target)
    labels = manifest.get("release_labels") or {}
    known = set(manifest["references"])
    found = {}
    for report in reports:
        label = add.release_label(report["annotation_info"], labels)
        bundles = [
            add.refseq_bundle(report, label),
            ensembl_bundle(report),
        ]
        unfinished = [
            bundle
            for bundle in bundles
            if bundle
            and (bundle not in known or not (common.ROOT / "bundles" / bundle).is_dir())
        ]
        if unfinished:
            found[report["accession"]] = unfinished
    for accession in add.mito_records(taxid):
        bundle = add.mito_bundle(accession)
        if bundle not in known or not (common.ROOT / "bundles" / bundle).is_dir():
            found[accession] = [bundle]
    return found


def add_target(target: str) -> list[str]:
    """Add the unfinished bundles of a target. Return those references/ holds.

    add.new_entries writes nothing for a bundle it cannot place. Such a
    bundle stays out of the list.
    """
    wanted = pending(target, common.load_manifest())
    if not wanted:
        print("Nothing to add.")
        return []
    add.save(add.new_entries(common.load_manifest(), list(wanted)))
    known = set(common.load_manifest()["references"])
    return [bundle for found in wanted.values() for bundle in found if bundle in known]
