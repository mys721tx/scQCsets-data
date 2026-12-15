# SPDX-License-Identifier: GPL-3.0-or-later
"""Benchmark the rules of the BLAST path against curated and VGNC lists.

The BLAST path keeps a target protein when its best human hit is a
member. reciprocal in lib/members.py has rules for ties, coverage, rank,
and chimeras. lib/accuracy.py names each setting a variant. The variant
paralog is the setting the snapshots use.

Each bundle belongs to one benchmark.

  loo     A curated bundle, such as mouse, rat, zebrafish, Xenopus, fly,
          worm, yeast, or Arabidopsis. It is searched against human as if
          it were a blast bundle. Its own lists are the truth. Only their
          protein-coding genes count. BLAST searches proteins alone.
  vgnc    A blast bundle of the seven species that VGNC names genome-wide.
          A VGNC gene whose HGNC ortholog is a member is a true member. A
          VGNC gene whose HGNC orthologs are all non-members contradicts
          a list that holds it. VGNC leaves many members unnamed. Its
          precision counts only the contradicted genes as errors.
  impact  Any other blast bundle. Its score counts the genes that each
          variant adds or drops.

The sentinel panel in benchmark/sentinels.tsv names real proteins and
whether a list should keep them. Some are true orthologs that tie a
human retrocopy or fuse ubiquitin to a ribosomal protein. Some are
fragments or chimeras that tie a member and an unrelated protein. Their
bundles are searched too.

A curated bundle searches human. Any other bundle searches the
reference that its snapshot searches.

The steps are search and score.

search runs BLAST once for each bundle and records every answer in
raw/accuracy/BUNDLE/. It fetches the bundle's files first. --prune then
deletes them. A bundle with a done file is skipped. The hits of the
members of each reference against that reference are recorded once in
raw/accuracy/rivals/.

score replays reciprocal under every variant from the recorded hits
alone. It writes benchmark/accuracy.tsv with one row for each
bundle, category, and variant. raw/accuracy/genes.tsv.gz holds the genes
behind the counts. benchmark/accuracy-summary.tsv sums each benchmark.
benchmark/accuracy-sentinels.tsv tells whether each sentinel holds.

list prints the bundles of the loo and vgnc benchmarks and the panel.
It puts the bundles of one assembly on one line. --bundles FILE adds
more bundles. The lines share no file. GNU parallel can run them side
by side.

environment:
  BLAST_BIN  The BLAST+ directory. Set it when the PATH lacks blastp.
  THREADS    The BLAST threads of each search. The default is 4.

examples:
  uv run scripts/accuracy.py list --bundles raw/batch/tie-mammals.txt
  THREADS=8 uv run scripts/accuracy.py search --prune GCA_000001635.9/Ensembl-116
  uv run scripts/accuracy.py score
"""

import tempfile
from collections import defaultdict
from pathlib import Path

from batch import prune, read_bundles
from lib import accuracy, common, jobs
from lib.members import Blast

HUMAN_DB = common.RAW / "batch" / "human-db"
SCORES = common.ROOT / "benchmark" / "accuracy.tsv"
SUMMARY = common.ROOT / "benchmark" / "accuracy-summary.tsv"
SENTINEL_SCORES = common.ROOT / "benchmark" / "accuracy-sentinels.tsv"
GENES = accuracy.OUT / "genes.tsv.gz"
SUMMARY_HEADER = (
    "benchmark",
    "category",
    "variant",
    "bundles",
    "predicted",
    "tp",
    "fp",
    "fn",
    "contradicted",
    "precision",
    "recall",
    "added",
    "dropped",
)


def default_bundles(manifest: dict) -> list[str]:
    """Return the bundles of the loo and vgnc benchmarks and the panel."""
    chosen = []
    for bundle, ref in manifest["references"].items():
        if ref.get("members") in (None, "hgnc"):
            continue
        if not accuracy.categories(ref, manifest):
            continue
        if accuracy.benchmark_of(ref) in ("loo", "vgnc"):
            chosen.append(bundle)
    chosen += [row[0] for row in accuracy.sentinels()]
    return list(dict.fromkeys(chosen))


def list_bundles(manifest: dict, extra: list[str]) -> None:
    lines: dict[str, list[str]] = defaultdict(list)
    for bundle in dict.fromkeys(default_bundles(manifest) + extra):
        lines[bundle.split("/")[0]].append(bundle)
    for bundles in lines.values():
        print(" ".join(bundles))


def search(manifest: dict, bundles: list[str], human_db: Path, keep: bool) -> None:
    todo = [b for b in bundles if not (accuracy.bundle_dir(b) / "done").exists()]
    if not todo:
        common.log(f"all {len(bundles)} bundles were searched before")
        return
    jobs.download(todo)
    with tempfile.TemporaryDirectory(dir=common.RAW) as scratch:
        blast = Blast(Path(scratch))
        references = accuracy.References(manifest, human_db, blast)
        outgroups = {}
        for number, bundle in enumerate(todo, 1):
            ref = manifest["references"][bundle]
            if ref.get("plastid") and not outgroups:
                outgroups = accuracy.outgroup_databases(blast, manifest)
            accuracy.search_bundle(blast, manifest, bundle, references, outgroups)
            common.log(f"searched {bundle}, {number}/{len(todo)} done")
    if not keep:
        freed = prune(todo)
        common.log(f"freed {freed / 1e6:.0f} MB")


def summarize(manifest: dict, scores: list[tuple], genes: list[tuple]) -> list[tuple]:
    """Sum the counts of each benchmark, category, and variant."""
    totals: dict[tuple, list] = {}
    for kind, _, _, category, variant, *counts in scores:
        total = totals.setdefault((kind, category, variant), [0, 0, 0, 0, 0, 0])
        total[0] += 1
        for index, value in enumerate(counts[:1] + counts[2:]):
            total[index + 1] += int(value or 0)
    # The genes each variant adds or drops against the baseline.
    sets: dict[tuple, set] = defaultdict(set)
    for kind, bundle, category, variant, gene, *_, status in genes:
        if status != "fn":
            sets[(kind, bundle, category, variant)].add(gene)
    changes: dict[tuple, list] = defaultdict(lambda: [0, 0])
    for (kind, bundle, category, variant), found in sets.items():
        base = sets.get((kind, bundle, category, accuracy.BASELINE), set())
        change = changes[(kind, category, variant)]
        change[0] += len(found - base)
        change[1] += len(base - found)
    rows = []
    for (kind, category, variant), total in sorted(totals.items()):
        bundles, predicted, tp, fp, fn, contradicted = total
        # VGNC leaves many members unnamed. Only a contradicted gene is an
        # error there.
        wrong = contradicted if kind == "vgnc" else fp
        precision = f"{tp / (tp + wrong):.4f}" if tp + wrong else ""
        recall = f"{tp / (tp + fn):.4f}" if tp + fn else ""
        added, dropped = changes[(kind, category, variant)]
        rows.append(
            (kind, category, variant, bundles, predicted, tp, fp, fn, contradicted)
            + (precision, recall, added, dropped)
        )
    return rows


def score(manifest: dict, bundles: list[str], human_db: Path) -> None:
    references = accuracy.References(manifest, human_db, None)
    scores, genes, panel = [], [], []
    for number, bundle in enumerate(bundles, 1):
        found = accuracy.replay_bundle(manifest, bundle, references)
        rows, details = accuracy.score_bundle(manifest, bundle, found)
        scores += rows
        genes += details
        panel += accuracy.score_sentinels(bundle, found)
        common.log(f"scored {bundle}, {number}/{len(bundles)} done")
    common.write_tsv(SCORES, accuracy.SCORE_HEADER, scores)
    common.write_tsv(SENTINEL_SCORES, accuracy.SENTINEL_HEADER, panel)
    common.write_tsv(GENES, accuracy.GENE_HEADER, genes)
    summary = summarize(manifest, scores, genes)
    common.write_tsv(SUMMARY, SUMMARY_HEADER, summary)
    for row in summary:
        print("\t".join(str(field) for field in row))
    # How many sentinels of each kind hold under each variant.
    tally: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for row in panel:
        case = "RPSA tie" if "RPSA2" in row[4] else row[4]
        count = tally[(row[5], case)]
        count[0] += row[7] == "true"
        count[1] += 1
    for (variant, case), (held, total) in sorted(tally.items()):
        print(f"sentinel\t{variant}\t{case}\t{held}/{total}")


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("step", choices=["list", "search", "score"])
    cli.add_argument("bundles", nargs="*", metavar="BUNDLE", help="The bundles to run.")
    cli.add_argument(
        "--bundles",
        dest="file",
        type=Path,
        metavar="FILE",
        help="Also run the bundle IDs on the lines of FILE.",
    )
    cli.add_argument(
        "--human-db",
        type=Path,
        default=HUMAN_DB,
        metavar="DIR",
        help="The human proteins and BLAST database. The default is "
        "raw/batch/human-db/.",
    )
    cli.add_argument(
        "--prune",
        action="store_true",
        help="With search, delete the files of the searched bundles.",
    )
    args = cli.parse_args()
    manifest = common.load_manifest()
    extra = list(args.bundles) + (read_bundles(args.file) if args.file else [])
    if args.step == "list":
        list_bundles(manifest, extra)
    elif args.step == "search":
        search(
            manifest, extra or default_bundles(manifest), args.human_db, not args.prune
        )
    else:
        done = [
            bundle
            for bundle in manifest["references"]
            if (accuracy.bundle_dir(bundle) / "done").exists()
        ]
        score(manifest, extra or done, args.human_db)


if __name__ == "__main__":
    main()
