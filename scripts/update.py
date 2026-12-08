# SPDX-License-Identifier: GPL-3.0-or-later
"""Add and build the new annotations of one species.

TARGET is an NCBI taxid or a RefSeq accession. A taxid takes every
current RefSeq annotation of the taxon and its Ensembl twin.

Either also takes the RefSeq mitochondrial genomes of the taxon. Each is
a bundle of its own.

The script runs the pipeline on the bundles that references/ lacks or
that have no lists yet. A run that stopped early resumes.

  1. add.py writes the reference files.
  2. download.py fetches their files and the resources.
  3. members.py refreshes the snapshots of their member source. A blast
     source searches only the new bundles. It fetches the human reference
     first.
  4. build.py writes their lists.
  5. fixture.py writes their rows of the test fixture. It merges them
     into fixture/genomes.tsv.
  6. check.py reports their flags.

It prints the paths to commit at the end. Set BLAST_BIN and THREADS as
for members.py.

--add-only stops after add.py. It prints the bundles to build on a line
that starts with "Bundles:". batch.py runs the other steps itself.

examples:
  uv run scripts/update.py 9544
  BLAST_BIN=/usr/local/ncbi/blast/bin uv run scripts/update.py GCF_049350105.2
"""

import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import check  # noqa: E402
import common  # noqa: E402
import discover  # noqa: E402

SCRIPTS = Path(__file__).resolve().parent


def run(script: str, *args: str) -> None:
    """Run a script of this directory.

    Its output is passed on line by line as it comes. A log then shows
    the step that is running.
    """
    command = [sys.executable, str(SCRIPTS / script), *args]
    print("$", " ".join(command[1:]), flush=True)
    subprocess.run(command, check=True, stdout=sys.stdout, stderr=sys.stderr)


def pending(target: str, manifest: dict) -> dict[str, list[str]]:
    """Return the accessions of a target with their unfinished bundles.

    A bundle is unfinished when references/ lacks it or bundles/ has no
    lists for it. A run that stopped early then resumes.
    """
    if target.startswith("GCF_"):
        reports = [discover.add.dataset_report(target)]
        taxid = reports[0]["organism"]["tax_id"]
    else:
        reports = discover.annotations(int(target))
        taxid = int(target)
    labels = manifest.get("release_labels") or {}
    known = set(manifest["references"])
    found = {}
    for report in reports:
        label = discover.add.release_label(report["annotation_info"], labels)
        bundles = [
            discover.add.refseq_bundle(report, label),
            discover.ensembl_bundle(report),
        ]
        unfinished = [
            bundle
            for bundle in bundles
            if bundle
            and (bundle not in known or not (common.ROOT / "bundles" / bundle).is_dir())
        ]
        if unfinished:
            found[report["accession"]] = unfinished
    for accession in discover.add.mito_records(taxid):
        bundle = discover.add.mito_bundle(accession)
        if bundle not in known or not (common.ROOT / "bundles" / bundle).is_dir():
            found[accession] = [bundle]
    return found


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("target", metavar="TARGET", help="A taxid or RefSeq accession.")
    cli.add_argument(
        "--add-only",
        action="store_true",
        help="Stop after add.py and print the bundles to build.",
    )
    args = cli.parse_args()
    manifest = common.load_manifest()
    wanted = pending(args.target, manifest)
    if not wanted:
        print("Nothing to add.")
        if args.add_only:
            print("Bundles:")
        return

    run("add.py", *wanted)
    known = set(common.load_manifest()["references"])
    bundles = [b for found in wanted.values() for b in found if b in known]
    if args.add_only:
        print("Bundles:", *bundles)
        return
    if not bundles:
        print("No new reference files.")
        return
    run("download.py", "--resources", *bundles)

    manifest = common.load_manifest()
    # A mitochondrial genome has no member source.
    sources = {manifest["references"][bundle]["members"] for bundle in bundles}
    sources.discard(None)
    for source in sorted(sources - {"blast"}):
        run("members.py", source)
    if "blast" in sources:
        # BLAST searches the proteins of the human reference too.
        run("download.py", manifest["blast"]["human"])
        run("members.py", "blast", *bundles)
    run("build.py", *bundles)
    run("fixture.py", *bundles)
    run("fixture.py", "--merge")

    results = check.check(manifest, bundles)
    print()
    for bundle, sizes, new, _ in results:
        print(bundle, sizes)
        for flag in new:
            print("  flag:", flag)
    paths = [f"references/{b}.yaml" for b in bundles] + [
        f"bundles/{b}" for b in bundles
    ]
    paths += [
        f"blast/{b}" for b in bundles if manifest["references"][b]["members"] == "blast"
    ]
    paths += sorted(sources - {"blast"})
    paths.append("fixture/genomes.tsv")
    print("\nCommit:", " ".join(paths))


if __name__ == "__main__":
    main()
