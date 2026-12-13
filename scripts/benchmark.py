# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the scanpy symbol rules with the lists.

The scanpy tutorials mark QC genes by the prefix of their symbol:

  mito        ^MT-
  ribosomal   ^RP[SL]
  hemoglobin  ^HB[^(P)]

Each rule runs twice. literal is the tutorial as written. insensitive
ignores case. It gives mouse and other species with lowercase symbols a
fair test. A gene's symbol is its Name, or its gene_id when it has no
Name. Count matrices name genes the same way. Pseudogenes by biotype are
left out on both sides, as the library's pseudogenes=False does.

The lists pass reads only bundles/ and retro/. It writes
benchmark/lists.tsv with one row for each list of every bundle.

columns of lists.tsv:
  bundle, clade, category  The list. The clade comes from survey/.
  genes  The members of the list.
  pseudogenes  The members whose biotype names a pseudogene.
  named  The other members that carry a usable symbol. The kind of a
         Name decides it. Symbols count in any case, as do approved HGNC
         symbols, tRNA and rRNA names, RNA family names, free text, and
         symbols with a copy number, a species prefix, or MT-. An empty
         Name does not. Neither does a Name equal to the gene_id,
         LOC12345, a locus tag, a systematic ID, a clone or ORF name, or a
         placeholder such as ncRNA or uncharacterized.
  literal, insensitive  The other members that each rule matches.
  retro  The other members that retro.py calls retrocopies.
  retro_matched  The retrocopies that the insensitive rule matches.

The universe pass also reads the annotation in raw/. It matches every
gene of the annotation against the rules. It writes
benchmark/universe/BUNDLE.tsv as soon as a bundle is done. A rerun skips
the bundles that have a file. Bundles without a local annotation are
skipped.

columns of universe/BUNDLE.tsv:
  category, variant  The rule.
  side  both, regex (the rule only), or list (the list only).
  group  Why a gene lies on one side.
         regex: organelle (on the mito or plastid sequence),
         pseudogene_name (RPL13AP17, Rpl13a-ps1), antisense (-AS1, -DT,
         -IT, -OT, -antisense), readthrough (RPL17-C18orf32), kinase
         (RPS6K), like (Rpl35rt, Rpl27l2), or other.
         list: unnamed (no usable symbol), case (only the insensitive rule
         matches), or other.
         both: retro when retro.py calls the gene a retrocopy.
  gene_id, symbol, biotype  The gene.

The summary pass counts the sides and groups of every universe file. It
writes benchmark/universe.tsv.

examples:
  uv run scripts/benchmark.py lists
  uv run scripts/benchmark.py universe
  uv run scripts/benchmark.py universe GCA_000001405.29/Ensembl-116
  uv run scripts/benchmark.py summary
"""

from concurrent.futures import ProcessPoolExecutor, as_completed

from lib import benchmark
from lib.common import load_manifest, log, parser, write_tsv


def lists() -> None:
    manifest = load_manifest()
    refs = manifest["references"]
    table = benchmark.clades()
    bundles = [bundle for bundle in refs if (benchmark.BUNDLES / bundle).is_dir()]
    rows = []
    for number, bundle in enumerate(bundles, 1):
        rows += benchmark.list_rows(bundle, refs[bundle], table)
        if number % 500 == 0 or number == len(bundles):
            log(f"lists: {number}/{len(bundles)} bundles")
    path = benchmark.OUT / "lists.tsv"
    log(f"{path}: {write_tsv(path, benchmark.LIST_HEADER, rows)} lists")


def universe_one(bundle: str) -> int:
    ref = load_manifest()["references"][bundle]
    rows = benchmark.universe_rows(bundle, ref)
    path = benchmark.OUT / "universe" / f"{bundle}.tsv"
    part = path.with_suffix(".part")
    write_tsv(part, benchmark.GENE_HEADER, rows)
    part.rename(path)
    return len(rows)


def universe(bundles: list[str], workers: int) -> None:
    refs = load_manifest()["references"]
    if not bundles:
        bundles = [
            bundle
            for bundle in refs
            if (benchmark.BUNDLES / bundle).is_dir()
            and benchmark.has_annotation(refs[bundle])
        ]
    todo = [
        bundle
        for bundle in bundles
        if not (benchmark.OUT / "universe" / f"{bundle}.tsv").exists()
    ]
    log(f"universe: {len(bundles) - len(todo)} done, {len(todo)} to do")
    failed = 0

    def report(number: int, bundle: str, result) -> None:
        nonlocal failed
        try:
            log(f"{number}/{len(todo)} {bundle}: {result()} genes")
        except Exception as error:  # noqa: BLE001
            failed += 1
            log(f"{number}/{len(todo)} {bundle}: failed: {error!r}")

    if workers == 1:
        for number, bundle in enumerate(todo, 1):
            report(number, bundle, lambda bundle=bundle: universe_one(bundle))
    else:
        with ProcessPoolExecutor(workers) as pool:
            jobs = {pool.submit(universe_one, bundle): bundle for bundle in todo}
            for number, job in enumerate(as_completed(jobs), 1):
                report(number, jobs[job], job.result)
    log(f"universe: {len(todo) - failed} written, {failed} failed")


def summary() -> None:
    refs = load_manifest()["references"]
    table = benchmark.clades()
    root = benchmark.OUT / "universe"
    rows = []
    for path in sorted(root.glob("*/*.tsv")):
        bundle = path.relative_to(root).with_suffix("").as_posix()
        clade = benchmark.clade(refs[bundle], table) if bundle in refs else ""
        rows += benchmark.summarize(bundle, clade, path)
    path = benchmark.OUT / "universe.tsv"
    log(f"{path}: {write_tsv(path, benchmark.SUMMARY_HEADER, rows)} rows")


def main() -> None:
    args = parser(__doc__)
    args.add_argument("command", choices=["lists", "universe", "summary"])
    args.add_argument("bundles", nargs="*", metavar="BUNDLE")
    args.add_argument(
        "--workers",
        type=int,
        default=4,
        help="The number of bundles the universe pass reads at once. "
        "The default is 4.",
    )
    args = args.parse_args()
    if args.command == "lists":
        lists()
    elif args.command == "universe":
        universe(args.bundles, args.workers)
    else:
        summary()


if __name__ == "__main__":
    main()
