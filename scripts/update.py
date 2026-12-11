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

Each step runs in this process. It prints a line that starts with "$"
as it begins. A failed step stops the script with its error.

It prints the paths to commit at the end. Set BLAST_BIN and THREADS as
for members.py.

examples:
  uv run scripts/update.py 9544
  BLAST_BIN=/usr/local/ncbi/blast/bin uv run scripts/update.py GCF_049350105.2
"""

from lib import check, common, jobs
from lib.fixture import merge


def step(name: str, function, *args):
    """Run one step after its "$" line."""
    print("$", jobs.label(name, args), flush=True)
    return function(*args)


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("target", metavar="TARGET", help="A taxid or RefSeq accession.")
    args = cli.parse_args()
    bundles = step("add", jobs.add, args.target)
    if not bundles:
        print("No new bundles to build.")
        return
    step("download", jobs.download, bundles, True)

    manifest = common.load_manifest()
    # A mitochondrial genome has no member source.
    sources = {manifest["references"][bundle]["members"] for bundle in bundles}
    sources.discard(None)
    for source in sorted(sources - {"blast"}):
        step("members", jobs.members, source)
    if "blast" in sources:
        # BLAST searches the proteins of the human reference too.
        step("download", jobs.download, [manifest["blast"]["human"]])
        step("members", jobs.members, "blast", bundles)
    step("build", jobs.build, bundles)
    step("fixture", jobs.fixture, bundles)
    out = common.ROOT / "fixture" / "genomes.tsv"
    print(f"{out}: {merge(out)} genes")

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
