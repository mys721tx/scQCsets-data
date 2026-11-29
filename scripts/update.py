# SPDX-License-Identifier: GPL-3.0-or-later
# /// script
# requires-python = ">=3.10"
# dependencies = ["ruamel.yaml>=0.18"]
# ///
"""Add and build the new annotations of one species.

TARGET is an NCBI taxid or a RefSeq accession. A taxid takes every
current RefSeq annotation of the taxon, with its Ensembl twin. The script
runs the pipeline on the bundles that references/ lacks or that have no
lists yet. A run that stopped early resumes.

  1. add.py writes the reference files.
  2. download.py fetches their files and the resources.
  3. members.py refreshes the snapshots of their member source. A blast
     source searches only the new bundles. It fetches the human reference
     first.
  4. build.py writes their lists.
  5. check.py reports their flags.

It prints the paths to commit at the end. Set BLAST_BIN and THREADS as
for members.py.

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


def run(script: str, *args: str) -> str:
    """Run a script of this directory. Return its output."""
    command = [sys.executable, str(SCRIPTS / script), *args]
    print("$", " ".join(command[1:]), flush=True)
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    sys.stdout.write(result.stdout)
    sys.stderr.write(result.stderr)
    return result.stdout


def pending(target: str, manifest: dict) -> dict[str, list[str]]:
    """Return the accessions of a target with their unfinished bundles.

    A bundle is unfinished when references/ lacks it or bundles/ has no
    lists for it. A run that stopped early then resumes.
    """
    if target.startswith("GCF_"):
        reports = [discover.add.dataset_report(target)]
    else:
        reports = discover.annotations(int(target))
    labels = manifest.get("release_labels") or {}
    known = set(manifest["references"])
    found = {}
    for report in reports:
        label = discover.add.release_label(report["annotation_info"]["name"], labels)
        bundles = [
            f"{report['accession']}__RefSeq-{label}",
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
    return found


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("target", metavar="TARGET", help="A taxid or RefSeq accession.")
    args = cli.parse_args()
    manifest = common.load_manifest()
    wanted = pending(args.target, manifest)
    if not wanted:
        print("Nothing to add.")
        return

    run("add.py", *wanted)
    known = set(common.load_manifest()["references"])
    bundles = [b for found in wanted.values() for b in found if b in known]
    if not bundles:
        print("No new reference files.")
        return
    run("download.py", "--resources", *bundles)

    manifest = common.load_manifest()
    sources = {manifest["references"][bundle]["members"] for bundle in bundles}
    for source in sorted(sources - {"blast"}):
        run("members.py", source)
    if "blast" in sources:
        # BLAST searches the proteins of the human reference too.
        run("download.py", manifest["blast"]["human"])
        run("members.py", "blast", *bundles)
    run("build.py", *bundles)

    results = [r for r in check.check(manifest) if r[0] in bundles]
    print()
    for bundle, sizes, new, _ in results:
        print(bundle, sizes)
        for flag in new:
            print("  flag:", flag)
    paths = [f"references/{b}.yaml" for b in bundles] + [
        f"bundles/{b}" for b in bundles
    ]
    if "blast" in sources:
        paths += [f"blast/{b}" for b in bundles]
    paths += sorted(sources - {"blast"})
    print("\nCommit:", " ".join(paths))


if __name__ == "__main__":
    main()
