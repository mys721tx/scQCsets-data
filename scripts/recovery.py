# SPDX-License-Identifier: GPL-3.0-or-later
"""Measure how well the BLAST path recovers the curated lists.

The curated species other than human are mouse, rat, zebrafish, X.
tropicalis, fly, worm, yeast, and Arabidopsis. Each one is searched as
if it were a blast bundle. Its own lists are the truth. Only their
protein-coding genes count. BLAST searches proteins alone. Each species
uses one RefSeq bundle. lib/recovery.py names them in SPECIES.

reciprocal in lib/members.py builds the ribosomal, mito_ribosomal, and
hemoglobin lists. The mito list holds the genes of the mitochondrial
sequence. BLAST plays no part in it. The benchmark leaves it out. Hemoglobin
exists only for the vertebrates.

Each species runs in two arms.

  A  The species searches human, the default reference.
  B  The species searches the nearest other curated species. It is held
     out of its own search. Mouse and rat search each other. Zebrafish
     searches X. tropicalis, and X. tropicalis searches mouse. Fly and
     worm search each other. Yeast and Arabidopsis have no other curated
     species in their kingdom. Their arm B searches human and equals
     arm A. The fly, worm, yeast, and Arabidopsis bundles are the clade
     references of references.yaml. Arm A shows how their clades would
     fare without them.

Each gene gets a status and a cause.

  tp        The arm finds a gene of the truth.
  fn        The arm misses a gene of the truth. The cause is the first
            step of reciprocal that loses it.
              absent_proteome  The gene has no protein in the proteome.
              evalue           No member hits it within the e-value.
              forward_cap      No member hits it, and a member of its
                               family hit as many proteins as the
                               forward search keeps.
              tie              The tie rule drops it. A member always
                               winning a tie brings it back.
              shared_domain    The near rival rule drops it. The hit lies
                               in a part the member shares with a
                               non-member.
              paralog_coverage The in-paralog rescue needs an alignment
                               over PARALOG_COVERAGE of the member. Lifting
                               that brings it back.
              plastid          The outgroup filter drops it.
              reverse_cap      No member is among its reverse hits, and it
                               had as many as the search keeps.
              reverse_evalue   No member is among its reverse hits.
              near_tie         Its best hit is a non-member. Its best
                               member hit reaches NEAR_TIE of it.
              outscored        Its best hit is a non-member by more.
  fp        The arm finds a gene outside the truth.
              list_noncoding   The list holds it as a gene that is not
                               protein coding.
              other_category   Another list of the bundle holds it.
              retrocopy        Its proteins have one CDS segment. A truth
                               gene of the same human member has more.
              extra_copy       A truth gene shares its human member.
              no_source_id     The annotation gives it no ID of the
                               curated source. The source cannot list it.
              uncurated_ortholog  Nothing in the truth shares its human
                               member. The curated list may lack it.
  unmapped  A curated ID that the list holds no gene for. It is left out
            of the scores. id_mapping means the annotation has no gene
            with the ID. unlisted means it has one off the list.

The steps are list, run, and summary.

run records the BLAST hits of each arm in raw/recovery/ and then scores them.
A species writes benchmark/recovery/SPECIES.tsv as soon as it is scored. A
rerun skips a species whose file exists. The hits of an arm with a done
file are reused. The causes replay reciprocal from the hits with one
rule lifted at a time.

summary reads the species files. It writes benchmark/recovery/summary.tsv
with precision, recall, and F1 for each species, category, and arm. It
writes benchmark/recovery/causes.tsv with the count of each cause. run ends
with it too.

The settings of reciprocal are options. A sweep varies them. --evalue,
--forward-targets, and --reverse-targets change the BLAST runs. Their
hits go to a directory of their own. The other options act on the
replay alone. Give each sweep its own --out. A results directory keeps
its settings in settings.tsv and refuses others.

list prints each species, its bundle, and the reference of each arm.

environment:
  BLAST_BIN  The BLAST+ directory. Set it when the PATH lacks blastp.
  THREADS    The BLAST threads of each search. The default is 4.

examples:
  uv run scripts/recovery.py list
  BLAST_BIN=/opt/homebrew/opt/blast/bin uv run scripts/recovery.py run yeast fly
  THREADS=64 uv run scripts/recovery.py run
  parallel --bar --joblog raw/recovery/run.joblog \
    'THREADS=8 uv run scripts/recovery.py run {} > raw/recovery/{}.log 2>&1' ::: \
    mouse rat zebrafish xenopus fly worm yeast arabidopsis
  uv run scripts/recovery.py run --near-tie 0.8 --out raw/recovery-near-tie-0.8
  uv run scripts/recovery.py summary
"""

import os
import sys
import tempfile
import traceback
from pathlib import Path

from lib import common, jobs, recovery
from lib.members import Blast, keyed


def check_settings(out: Path, settings: recovery.Settings) -> None:
    """Write the settings of a results directory, or check them."""
    path = out / "settings.tsv"
    if path.exists():
        saved = recovery.settings_from(dict(common.read_tsv(path)))
        if saved != settings:
            raise SystemExit(f"{out} holds results of other settings: {saved}")
        return
    part = path.with_name(f"settings.{os.getpid()}.part")
    common.write_tsv(part, ("setting", "value"), settings.rows())
    part.rename(path)


def gene_table(manifest: dict, bundle: str, raw: Path) -> dict[str, dict]:
    path = recovery.genes_path(raw, bundle)
    if not path.exists():
        recovery.write_genes(manifest, bundle, path)
    return recovery.read_genes(path)


def run_species(
    manifest: dict,
    species: str,
    arms: list[str],
    raw: Path,
    out: Path,
    settings: recovery.Settings,
    human_db: Path,
) -> None:
    """Record and score the arms of one species. Write its results file."""
    bundle = recovery.SPECIES[species].bundle
    ref = manifest["references"][bundle]
    references = {arm: recovery.reference_of(manifest, species, arm) for arm in arms}
    jobs.download([bundle, *dict.fromkeys(references.values())])
    proteomes = recovery.Proteomes(manifest, human_db)
    with tempfile.TemporaryDirectory(dir=common.RAW) as scratch:
        blast = Blast(Path(scratch))
        target = None
        outgroups: dict[str, Path] = {}
        for arm, reference in references.items():
            directory = recovery.record_dir(raw, settings, bundle, reference)
            if (directory / "done").exists():
                continue
            if target is None:
                sequences, gene_of, protein_of = keyed(ref)
                target = (
                    sequences,
                    gene_of,
                    protein_of,
                    blast.database("target", sequences),
                )
            if ref.get("plastid") and not outgroups:
                outgroups = recovery.outgroup_databases(blast, manifest)
            recovery.record(
                blast,
                manifest,
                bundle,
                reference,
                proteomes,
                target,
                outgroups,
                raw,
                settings,
            )
            common.log(f"{species}: searched arm {arm} against {reference}")
    genes = gene_table(manifest, bundle, raw)
    source = ref["members"]
    scope = recovery.source_scope(manifest, bundle)
    annotated_ids = {info["source_id"] for info in genes.values()} - {""}
    lists = {
        category: set(recovery.list_genes(bundle, category))
        for category in ref["categories"]
    }
    rows = []
    for arm, reference in references.items():
        recorded = recovery.Recorded.read(raw, settings, bundle, reference)
        reference_genes = gene_table(manifest, reference, raw)
        names = {gene: info["Name"] for gene, info in reference_genes.items()}
        proteins, _ = proteomes.get(reference)
        reference_source = manifest["references"][reference]["members"]
        plastid = None
        if ref.get("plastid") and reference == manifest["blast"]["human"]:
            plastid = ref
        for category in recorded.categories:
            truth_list = recovery.list_genes(bundle, category)
            members_of = recovery.member_ids(reference, category)
            by_source = recovery.source_hgnc(reference_source, category)
            member_hgnc = {
                gene: by_source.get(
                    reference_genes.get(gene, {}).get("source_id"), set()
                )
                for gene in members_of
            }
            truth_ids = recovery.truth_hgnc(source, category)
            own_hgnc = {
                gene: truth_ids.get(genes.get(gene, {}).get("source_id"), set())
                for gene in truth_list
            }
            others = {name: held for name, held in lists.items() if name != category}
            found = recovery.score_category(
                category,
                recorded,
                truth_list,
                others,
                genes,
                members_of,
                member_hgnc,
                own_hgnc,
                names,
                proteins,
                settings,
                plastid,
            )
            listed_ids = {genes.get(gene, {}).get("source_id") for gene in truth_list}
            found += recovery.unmapped(truth_ids, listed_ids, annotated_ids, scope)
            rows += [(arm, reference, category, *row) for row in found]
    # Species that run side by side read each other's files for the
    # summary. A file appears only when it is whole.
    path = out / f"{species}.tsv"
    part = path.with_name(f"{path.name}.part")
    common.write_tsv(part, recovery.RESULT_HEADER, rows)
    part.rename(path)


def summary(out: Path) -> None:
    rows = []
    for species, entry in recovery.SPECIES.items():
        path = out / f"{species}.tsv"
        if path.exists():
            rows += [(species, entry.bundle, *row) for row in common.read_tsv(path)]
    table, causes = recovery.summarize(rows)
    common.write_tsv(out / "summary.tsv", recovery.SUMMARY_HEADER, table)
    common.write_tsv(out / "causes.tsv", recovery.CAUSE_HEADER, causes)
    print("\t".join(recovery.SUMMARY_HEADER))
    for row in table:
        print("\t".join(str(field) for field in row))


def main() -> None:
    cli = common.parser(__doc__)
    cli.add_argument("step", choices=["list", "run", "summary"])
    cli.add_argument(
        "species",
        nargs="*",
        metavar="SPECIES",
        help=f"The species to run. The default is all: {', '.join(recovery.SPECIES)}.",
    )
    cli.add_argument(
        "--arms",
        nargs="+",
        choices=recovery.ARMS,
        default=list(recovery.ARMS),
        help="The arms.",
    )
    cli.add_argument(
        "--out",
        type=Path,
        default=recovery.RESULTS,
        metavar="DIR",
        help="The results directory. The default is benchmark/recovery/.",
    )
    cli.add_argument(
        "--raw",
        type=Path,
        default=recovery.OUT,
        metavar="DIR",
        help="The directory of the hits. The default is raw/recovery/.",
    )
    cli.add_argument(
        "--human-db",
        type=Path,
        default=common.RAW / "batch" / "human-db",
        metavar="DIR",
        help="The human proteins and BLAST database. The curated references "
        "go beside it in reference-db/. The default is raw/batch/human-db/.",
    )
    cli.add_argument("--force", action="store_true", help="Score the species again.")
    defaults = recovery.Settings()
    for name, value in defaults.rows():
        cli.add_argument(
            f"--{name.replace('_', '-')}",
            default=value,
            metavar="VALUE",
            help=f"The {name} setting. The default is {value}.",
        )
    args = cli.parse_args()
    manifest = common.load_manifest()
    chosen = args.species or list(recovery.SPECIES)
    unknown = [name for name in chosen if name not in recovery.SPECIES]
    if unknown:
        cli.error(f"unknown species {', '.join(unknown)}")
    if args.step == "list":
        for name in chosen:
            arms = [recovery.reference_of(manifest, name, arm) for arm in recovery.ARMS]
            print("\t".join([name, recovery.SPECIES[name].bundle, *arms]))
        return
    if args.step == "summary":
        summary(args.out)
        return
    settings = recovery.settings_from(
        {name: getattr(args, name) for name, _ in defaults.rows()}
    )
    args.out.mkdir(parents=True, exist_ok=True)
    check_settings(args.out, settings)
    failed = []
    for number, name in enumerate(chosen, 1):
        if (args.out / f"{name}.tsv").exists() and not args.force:
            common.log(f"{name} was scored before, {number}/{len(chosen)} done")
            continue
        try:
            run_species(
                manifest, name, args.arms, args.raw, args.out, settings, args.human_db
            )
        except Exception:
            failed.append(name)
            common.log(f"{name} failed:\n{traceback.format_exc()}")
        common.log(f"{name} done, {number}/{len(chosen)} done, {len(failed)} failed")
    summary(args.out)
    if failed:
        common.log(f"failed: {' '.join(failed)}")
        sys.exit(1)


if __name__ == "__main__":
    main()
