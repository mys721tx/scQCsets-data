# SPDX-License-Identifier: GPL-3.0-or-later
"""Score the reciprocal BLAST path against the curated species.

scripts/recovery.py describes the experiment, its arms, and its output.
"""

import gzip
import math
import re
from collections import Counter, defaultdict
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import asdict, dataclass, fields
from pathlib import Path

from . import members
from .accuracy import Length, Replay, read_hits, slug, write_hits
from .build import GENE_ID, GENE_TYPES, NCBI_GENE, bridge_ids, gff3_gene, primary_seqids
from .common import (
    ERRORS,
    RAW,
    ROOT,
    local_path,
    read_lines,
    read_tsv,
    truth_path,
    write_tsv,
)
from .members import (
    Blast,
    Rules,
    drop_plastid,
    fasta,
    gene_residues,
    organelle_genes,
    reciprocal,
)

OUT = RAW / "recovery"
RESULTS = ROOT / "benchmark" / "recovery"
# reciprocal builds these categories. The mito list holds the genes of the
# mitochondrial sequence. BLAST plays no part in it.
CATEGORIES = ("ribosomal", "mito_ribosomal", "hemoglobin")
OUTGROUPS = ("cyanobacterium", "alphaproteobacterium")
# The rules the snapshots use.
BASELINE = Rules()


@dataclass(frozen=True)
class Species:
    """A curated species, its bundle, and its nearest other curated species.

    nearest names another key of SPECIES. None means human.
    """

    name: str
    bundle: str
    nearest: str | None


# One RefSeq bundle per species keeps the gene IDs alike. The fly, worm,
# and yeast bundles are the clade references of references.yaml. Human
# and zebrafish are equally far from the tetrapods. Zebrafish takes
# Xenopus, the curated tetrapod outside the mammals. Xenopus takes mouse.
# Fly and worm are the two curated ecdysozoans. Yeast and Arabidopsis
# have no other curated species in their kingdom.
SPECIES = {
    "mouse": Species("Mouse", "GCA_000001635.9/RefSeq-RS_2024_02", "rat"),
    "rat": Species("Rat", "GCA_036323735.1/RefSeq-RS_2026_08", "mouse"),
    "zebrafish": Species("Zebrafish", "GCA_049306965.1/RefSeq-RS_2026_08", "xenopus"),
    "xenopus": Species("X. tropicalis", "GCA_000004195.4/RefSeq-RS_2026_09", "mouse"),
    "fly": Species("Fly", "GCA_000001215.4/RefSeq-FlyBase_6.54", "worm"),
    "worm": Species("Worm", "GCA_000002985.3/RefSeq-WormBase_WS298", "fly"),
    "yeast": Species("Yeast", "GCA_000146045.2/RefSeq-SGD_R64-5-1", None),
    "arabidopsis": Species("Arabidopsis", "GCA_000001735.2/RefSeq-Araport11", None),
}
ARMS = ("A", "B")


def reference_of(manifest: dict, species: str, arm: str) -> str:
    """Return the bundle that an arm searches for a species.

    Arm A searches human. Arm B searches the nearest other curated species.
    """
    nearest = SPECIES[species].nearest
    if arm == "A" or nearest is None:
        return manifest["blast"]["human"]
    if arm == "B":
        return SPECIES[nearest].bundle
    raise ValueError(f"unknown arm {arm}")


@dataclass(frozen=True)
class Settings:
    """The settings of reciprocal that the experiment can vary.

    evalue, forward_targets, and reverse_targets change the BLAST runs.
    Each setting of the three records its hits apart. The rest act only
    when the hits are replayed. The defaults are those of lib/members.py.
    """

    evalue: str = members.EVALUE
    forward_targets: str = members.FORWARD_TARGETS
    reverse_targets: str = members.REVERSE_TARGETS
    paralog_coverage: float = members.PARALOG_COVERAGE
    near_tie: float = members.NEAR_TIE
    slack: int = members.SLACK

    def search_key(self) -> str:
        """Return the name of the directory of the hits of these settings."""
        return f"e{self.evalue}_f{self.forward_targets}_r{self.reverse_targets}"

    def rows(self) -> list[tuple[str, str]]:
        return [(name, str(value)) for name, value in asdict(self).items()]


def settings_from(values: dict[str, str]) -> Settings:
    """Return the settings with some values given as text."""
    kinds = {field.name: type(field.default) for field in fields(Settings)}
    return Settings(**{name: kinds[name](value) for name, value in values.items()})


# The module globals of lib/members.py that each setting stands for.
GLOBALS = {
    "evalue": "EVALUE",
    "paralog_coverage": "PARALOG_COVERAGE",
    "near_tie": "NEAR_TIE",
    "slack": "SLACK",
}


@contextmanager
def patched(settings: Settings, **extra: float) -> Iterator[None]:
    """Set the globals of lib/members.py to the settings for a while.

    extra overrides single globals by their own names, such as NEAR_TIE.
    """
    values = {GLOBALS[name]: getattr(settings, name) for name in GLOBALS}
    values.update(extra)
    old = {name: getattr(members, name) for name in values}
    try:
        for name, value in values.items():
            setattr(members, name, value)
        yield
    finally:
        for name, value in old.items():
            setattr(members, name, value)


# The rules each ablation lifts, in order. A miss that one of them brings
# back gets its name as the cause. Each step keeps the steps before it.
ABLATIONS = (
    ("tie", {}),
    ("shared_domain", {"NEAR_TIE": math.inf}),
    ("paralog_coverage", {"NEAR_TIE": math.inf, "PARALOG_COVERAGE": 0.0}),
)


def record_dir(out: Path, settings: Settings, bundle: str, reference: str) -> Path:
    return out / settings.search_key() / slug(bundle) / slug(reference)


def rivals_path(out: Path, settings: Settings, reference: str) -> Path:
    return out / settings.search_key() / "rivals" / f"{slug(reference)}.tsv.gz"


def genes_path(out: Path, bundle: str) -> Path:
    return out / "genes" / f"{slug(bundle)}.tsv.gz"


GENE_TABLE = ("gene_id", "Name", "biotype", "source_id", "proteins", "cds_exons")


def source_ids(manifest: dict, bundle: str) -> dict[str, tuple[str, str, str]]:
    """Return the Name, biotype, and source ID of each gene of an annotation.

    The source ID is the ID of the bundle's member source, such as an MGI
    or ZFIN ID. It is found as build.py finds it. Genes off the primary
    sequences are left out, as build.py leaves them out. A gene without a
    source ID gets an empty one.
    """
    ref = manifest["references"][bundle]
    files = ref["files"]
    pattern = re.compile(manifest["members"][ref["members"]]["pattern"])
    primary = primary_seqids(local_path(files["assembly_report"]))
    primary |= {ref.get("mito"), ref.get("plastid")} - {None}
    linked: dict[str, str] = {}
    if bridge := ref.get("xref_bridge"):
        linked = bridge_ids(manifest["references"][bridge], pattern)
    pending = []
    for line in read_lines(files["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9:
            continue
        if field[2] not in GENE_TYPES:
            if (gene := GENE_ID.search(field[8])) and (
                match := pattern.search(field[8])
            ):
                linked.setdefault(gene.group(), match.group())
            continue
        if field[0] in primary:
            pending.append(field[8])
    found = {}
    for attributes in pending:
        xref = ""
        if match := pattern.search(attributes):
            xref = match.group()
        elif gene := GENE_ID.search(attributes):
            xref = linked.get(gene.group(), "")
        elif match := NCBI_GENE.search(attributes):
            xref = linked.get("GeneID:" + match.group(1), "")
        gene_id, name, biotype = gff3_gene(attributes, True)
        found.setdefault(gene_id, (name, biotype, xref))
    return found


VERSION = re.compile(r"\.[0-9]+$")


def cds_counts(ref: dict) -> dict[str, int]:
    """Return the number of CDS lines of each protein ID, with and without version."""
    counts: Counter = Counter()
    for line in read_lines(ref["files"]["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9 or field[2] != "CDS":
            continue
        match = re.search(r"protein_id=([^;]+)", field[8])
        protein = match.group(1) if match else ""
        if not protein and (match := re.search(r"ID=CDS:([^;]+)", field[8])):
            protein = match.group(1)
        if protein:
            counts[protein] += 1
    for protein, count in list(counts.items()):
        counts.setdefault(VERSION.sub("", protein), count)
    return counts


def write_genes(manifest: dict, bundle: str, path: Path) -> None:
    """Write the gene table of a bundle.

    Each gene of the annotation or the proteome gets a row. proteins counts
    its distinct sequences. cds_exons is the most CDS segments of any of
    its proteins.
    """
    ref = manifest["references"][bundle]
    annotated = source_ids(manifest, bundle)
    exons = cds_counts(ref)
    sequences: Counter = Counter()
    most: dict[str, int] = {}
    for gene, protein, _ in members.proteins(ref):
        sequences[gene] += 1
        count = exons.get(protein) or exons.get(VERSION.sub("", protein), 0)
        most[gene] = max(most.get(gene, 0), count)
    rows = [
        (gene, *annotated.get(gene, ("", "", "")), sequences[gene], most.get(gene, 0))
        for gene in sorted(set(annotated) | set(sequences))
    ]
    # Species that run side by side share the tables of their references.
    # write_hits writes a part of its own and renames it.
    write_hits(path, [GENE_TABLE, *([str(value) for value in row] for row in rows)])


def read_genes(path: Path) -> dict[str, dict]:
    """Return the rows of a gene table by gene ID."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors=ERRORS) as handle:
        handle.readline()
        found = {}
        for line in handle:
            row = line.rstrip("\n").split("\t")
            found[row[0]] = {
                "Name": row[1],
                "biotype": row[2],
                "source_id": row[3],
                "proteins": int(row[4]),
                "cds_exons": int(row[5]),
            }
    return found


def list_genes(bundle: str, category: str) -> dict[str, tuple[str, str]]:
    """Return the Name and biotype of each gene of a list of a bundle."""
    path = ROOT / "bundles" / bundle / f"{category}.tsv"
    if not path.exists():
        return {}
    return {row[0]: (row[1], row[2]) for row in read_tsv(path)}


def truth_hgnc(source: str, category: str) -> dict[str, set[str]]:
    """Return the human members of each gene of a curated source.

    A Complex Portal member without a human ortholog maps to no member.
    """
    path = truth_path(source, category)
    found: dict[str, set[str]] = defaultdict(set)
    if path.exists():
        for row in read_tsv(path):
            found[row[0]]
            if row[1]:
                found[row[0]].add(row[1])
    return dict(found)


def source_hgnc(source: str, category: str) -> dict[str, set[str]]:
    """Return the human members of each source ID. HGNC maps to itself."""
    if source == "hgnc":
        return {row[0]: {row[0]} for row in read_tsv(truth_path(source, category))}
    return truth_hgnc(source, category)


def alliance_taxa(manifest: dict) -> dict[str, set[str]]:
    """Return the NCBI taxa of each gene in the Alliance orthology file.

    The IDs have their prefix cut as members.alliance_members cuts it.
    """
    taxa: dict[str, set[str]] = defaultdict(set)
    path = local_path(manifest["resources"]["alliance_orthology"])
    with gzip.open(path, "rt", encoding="utf-8", errors=ERRORS) as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("Gene1ID"):
                continue
            field = line.split("\t", 7)
            for gene, taxon in ((field[0], field[2]), (field[4], field[6])):
                prefix = gene.split(":")[0]
                gene = gene if prefix == "MGI" else gene[len(prefix) + 1 :]
                taxa[gene].add(taxon.removeprefix("NCBITaxon:"))
    return taxa


def source_scope(manifest: dict, bundle: str) -> set[str] | None:
    """Return the source IDs of the bundle's own taxon, or None for all.

    Xenbase serves two Xenopus species. Its snapshot mixes their genes.
    The Alliance file tells them apart. A source of one species needs no
    scope.
    """
    ref = manifest["references"][bundle]
    source = manifest["members"][ref["members"]]
    if not source.get("alliance") or len(source.get("taxa", [])) < 2:
        return None
    if ref["members"] == "sgd":
        return None
    taxid = str(ref["taxid"])
    return {gene for gene, taxa in alliance_taxa(manifest).items() if taxid in taxa}


class Proteomes:
    """Load each searched proteome and its BLAST database once."""

    def __init__(self, manifest: dict, human_db: Path) -> None:
        self.manifest = manifest
        self.human_db = human_db
        self.loaded: dict[str, tuple[dict[str, str], Path]] = {}

    def get(self, bundle: str) -> tuple[dict[str, str], Path]:
        if bundle not in self.loaded:
            if bundle == self.manifest["blast"]["human"]:
                found = members.shared_human(self.human_db, self.manifest)
            else:
                directory = members.reference_directory(self.human_db, bundle)
                found = members.shared_proteome(
                    directory, self.manifest, bundle, "reference"
                )
            self.loaded[bundle] = found
        return self.loaded[bundle]


def shared_categories(manifest: dict, bundle: str, reference: str) -> list[str]:
    """Return the categories that both a bundle and its reference list."""
    target = manifest["references"][bundle]["categories"]
    searched = manifest["references"][reference]["categories"]
    return [name for name in CATEGORIES if name in target and name in searched]


def member_ids(reference: str, category: str) -> dict[str, str]:
    return {gene: name for gene, (name, _) in list_genes(reference, category).items()}


def record_rivals(
    blast: Blast,
    manifest: dict,
    reference: str,
    proteomes: Proteomes,
    out: Path,
    settings: Settings,
) -> None:
    """Record the hits of every member of a reference against the reference."""
    path = rivals_path(out, settings, reference)
    if path.exists():
        return
    proteins, database = proteomes.get(reference)
    wanted: set[str] = set()
    for category in CATEGORIES:
        wanted |= set(member_ids(reference, category))
    query = blast.fasta("rivals", proteins, wanted)
    with patched(settings):
        write_hits(path, blast.search(query, database, settings.reverse_targets))


def record(
    blast: Blast,
    manifest: dict,
    bundle: str,
    reference: str,
    proteomes: Proteomes,
    target: tuple[dict, dict, dict, Path],
    outgroups: dict[str, Path],
    out: Path,
    settings: Settings,
) -> None:
    """Record every BLAST answer that reciprocal needs for one arm.

    The forward search runs once per category. The reverse search runs
    once for the candidates of all categories. A plastid bundle searched
    against human also searches the outgroups, as the snapshots do. The
    file done marks an arm whose searches all ended.
    """
    directory = record_dir(out, settings, bundle, reference)
    if (directory / "done").exists():
        return
    record_rivals(blast, manifest, reference, proteomes, out, settings)
    sequences, gene_of, protein_of, target_db = target
    proteins, database = proteomes.get(reference)
    dbsize = gene_residues(sequences, gene_of)
    candidates: set[str] = set()
    chosen = []
    with patched(settings):
        for category in shared_categories(manifest, bundle, reference):
            query = blast.fasta("members", proteins, member_ids(reference, category))
            hits = list(
                blast.search(query, target_db, settings.forward_targets, dbsize)
            )
            write_hits(directory / f"forward-{category}.tsv.gz", hits)
            candidates |= {hit[1] for hit in hits}
            chosen.append((category,))
        query = blast.fasta("candidates", sequences, candidates)
        write_hits(
            directory / "reverse.tsv.gz",
            blast.search(query, database, settings.reverse_targets),
        )
        ref = manifest["references"][bundle]
        if ref.get("plastid") and reference == manifest["blast"]["human"]:
            for name, outgroup in outgroups.items():
                write_hits(
                    directory / f"{name}.tsv.gz",
                    blast.search(query, outgroup, settings.reverse_targets),
                )
            write_tsv(
                directory / "organelles.tsv",
                ("gene_id", "seqid"),
                organelle_genes(ref).items(),
            )
    rows = [
        (key, gene_of[key], protein_of[key], str(len(sequences[key])))
        for key in sorted(candidates, key=lambda key: int(key[1:]))
    ]
    write_tsv(
        directory / "proteins.tsv", ("key", "gene_id", "protein_id", "length"), rows
    )
    write_tsv(directory / "categories.tsv", ("category",), chosen)
    (directory / "done").touch()


def outgroup_databases(blast: Blast, manifest: dict) -> dict[str, Path]:
    resources = manifest["resources"]
    return {
        name: blast.database(name, fasta(resources[manifest["blast"][name]]))
        for name in OUTGROUPS
    }


@dataclass
class Recorded:
    """The recorded hits of one arm, read back for the replays."""

    directory: Path
    target: dict[str, Length]
    gene_of: dict[str, str]
    protein_of: dict[str, str]
    reverse: list[list[str]]
    rivals: list[list[str]]
    categories: list[str]

    @classmethod
    def read(cls, out: Path, settings: Settings, bundle: str, reference: str):
        directory = record_dir(out, settings, bundle, reference)
        proteins = read_tsv(directory / "proteins.tsv")
        return cls(
            directory,
            {row[0]: Length(int(row[3])) for row in proteins},
            {row[0]: row[1] for row in proteins},
            {row[0]: row[2] for row in proteins},
            read_hits(directory / "reverse.tsv.gz"),
            read_hits(rivals_path(out, settings, reference)),
            [row[0] for row in read_tsv(directory / "categories.tsv")],
        )

    def forward(self, category: str) -> list[list[str]]:
        return read_hits(self.directory / f"forward-{category}.tsv.gz")


def replay(
    recorded: Recorded,
    category: str,
    members_of: dict[str, str],
    reference_proteins: dict,
    settings: Settings,
    rules: Rules = BASELINE,
    plastid: dict | None = None,
    **extra: float,
) -> tuple[dict[str, tuple], dict[str, tuple]]:
    """Replay reciprocal for one category from the recorded hits.

    plastid holds the bundle's reference entry when the outgroups apply.
    Return the rows of reciprocal by gene, before and after the plastid
    filter.
    """
    tables: dict = {
        "members": recorded.forward(category),
        "candidates": recorded.reverse,
        "rivals": recorded.rivals,
    }
    located = None
    if plastid is not None:
        located = dict(read_tsv(recorded.directory / "organelles.tsv"))
        for name in OUTGROUPS:
            tables[("kept", name)] = read_hits(recorded.directory / f"{name}.tsv.gz")
    blast = Replay(tables)
    with patched(settings, **extra):
        rows = reciprocal(
            blast,
            members_of,
            reference_proteins,
            "reference",
            recorded.target,
            "target",
            recorded.gene_of,
            rules=rules,
        )
        kept = rows
        if plastid is not None:
            kept = drop_plastid(
                blast, rows, plastid, recorded.target, list(OUTGROUPS), located
            )
    return {row[0]: row for row in rows}, {row[0]: row for row in kept}


@dataclass
class Evidence:
    """What the recorded hits tell about one gene of the truth.

    in_proteome tells whether the gene has a protein. forward tells
    whether a member hit any of its proteins. forward_capped tells
    whether a member that names its human member hit as many proteins as
    the search keeps. reverse_member is the best bitscore of a member
    among the reverse hits of its proteins. reverse_top is the best hit of
    that protein, and top_is_member tells whether it is a member.
    reverse_capped tells whether a protein had as many reverse hits as the
    search keeps. recovered names the first ablation that brings the gene
    back. plastid tells whether the outgroup filter dropped it.
    """

    in_proteome: bool = True
    forward: bool = True
    forward_capped: bool = False
    reverse_member: float | None = None
    reverse_top: float | None = None
    top_is_member: bool = False
    reverse_capped: bool = False
    recovered: str | None = None
    plastid: bool = False


def miss_cause(evidence: Evidence, near_tie: float) -> str:
    """Return the cause of a curated gene that the arm misses.

    The checks run in the order the gene meets the steps of reciprocal.
    """
    if not evidence.in_proteome:
        return "absent_proteome"
    if not evidence.forward:
        return "forward_cap" if evidence.forward_capped else "evalue"
    if evidence.recovered:
        return evidence.recovered
    if evidence.plastid:
        return "plastid"
    if evidence.reverse_member is None:
        return "reverse_cap" if evidence.reverse_capped else "reverse_evalue"
    if not evidence.top_is_member and evidence.reverse_top is not None:
        if evidence.reverse_member >= near_tie * evidence.reverse_top:
            return "near_tie"
        return "outscored"
    return "other"


@dataclass
class Extra:
    """What tells about one gene that an arm finds outside the truth.

    listed tells whether the list holds it with a biotype other than
    protein_coding. other_category names another list that holds it.
    single_exon tells whether its proteins have one CDS segment.
    siblings holds the CDS segment counts of the truth genes that share
    its human member. has_source tells whether the annotation gives it a
    source ID.
    """

    listed: bool = False
    other_category: str = ""
    single_exon: bool = False
    siblings: tuple[int, ...] = ()
    has_source: bool = True


def false_cause(extra: Extra) -> str:
    """Return the cause of a gene that an arm finds outside the truth."""
    if extra.listed:
        return "list_noncoding"
    if extra.other_category:
        return "other_category"
    if extra.siblings and extra.single_exon and max(extra.siblings) > 1:
        return "retrocopy"
    if extra.siblings:
        return "extra_copy"
    if not extra.has_source:
        return "no_source_id"
    return "uncurated_ortholog"


@dataclass(frozen=True)
class Scores:
    tp: int
    fp: int
    fn: int

    @property
    def precision(self) -> float | None:
        return self.tp / (self.tp + self.fp) if self.tp + self.fp else None

    @property
    def recall(self) -> float | None:
        return self.tp / (self.tp + self.fn) if self.tp + self.fn else None

    @property
    def f1(self) -> float | None:
        p, r = self.precision, self.recall
        if p is None or r is None or p + r == 0:
            return None
        return 2 * p * r / (p + r)


def fraction(value: float | None) -> str:
    return "" if value is None else f"{value:.4f}"


RESULT_HEADER = (
    "arm",
    "reference",
    "category",
    "status",
    "cause",
    "gene_id",
    "Name",
    "member_gene_id",
    "member_Name",
    "bitscore",
    "detail",
)


def gene_evidence(
    gene: str,
    keys: list[str],
    in_proteome: bool,
    forward: list[list[str]],
    reverse: dict[str, list[list[str]]],
    members_of: dict[str, str],
    member_hgnc: dict[str, set[str]],
    own_hgnc: set[str],
    settings: Settings,
) -> tuple[Evidence, str]:
    """Return the evidence on a missed gene and a note on its best rival."""
    evidence = Evidence(in_proteome=in_proteome)
    hit_keys = {hit[1] for hit in forward}
    if not set(keys) & hit_keys:
        evidence.forward = False
        counts = Counter(hit[0] for hit in forward)
        cap = int(settings.forward_targets)
        own = [m for m in members_of if member_hgnc.get(m, set()) & own_hgnc]
        evidence.forward_capped = any(counts[m] >= cap for m in own)
        return evidence, ""
    best_key, best_member = None, None
    for key in keys:
        hits = reverse.get(key, [])
        if len({hit[1] for hit in hits}) >= int(settings.reverse_targets):
            evidence.reverse_capped = True
        scores = [float(hit[5]) for hit in hits if hit[1] in members_of]
        if scores and (best_member is None or max(scores) > best_member):
            best_key, best_member = key, max(scores)
    if best_key is None:
        return evidence, ""
    evidence.reverse_member = best_member
    top = max(reverse[best_key], key=lambda hit: float(hit[5]))
    evidence.reverse_top = float(top[5])
    evidence.top_is_member = top[1] in members_of or float(top[5]) <= best_member
    return evidence, top[1]


def score_category(
    category: str,
    recorded: Recorded,
    truth_list: dict[str, tuple[str, str]],
    other_lists: dict[str, set[str]],
    genes: dict[str, dict],
    members_of: dict[str, str],
    member_hgnc: dict[str, set[str]],
    own_hgnc: dict[str, set[str]],
    reference_names: dict[str, str],
    reference_proteins: dict,
    settings: Settings,
    plastid: dict | None = None,
) -> list[tuple]:
    """Return the gene rows of one category of one arm.

    Each row gives status, cause, gene_id, Name, member_gene_id,
    member_Name, bitscore, and detail. own_hgnc gives the human members
    of each truth gene by gene ID.
    """
    truth = {
        gene for gene, (_, biotype) in truth_list.items() if biotype == "protein_coding"
    }
    before, found = replay(
        recorded, category, members_of, reference_proteins, settings, plastid=plastid
    )
    missed = truth - set(found)
    recovered: dict[str, str] = {}
    for name, extra in ABLATIONS:
        if not missed - set(recovered):
            break
        _, again = replay(
            recorded,
            category,
            members_of,
            reference_proteins,
            settings,
            Rules(tie="member"),
            plastid,
            **extra,
        )
        for gene in missed & set(again):
            recovered.setdefault(gene, name)
    keys_of: dict[str, list[str]] = defaultdict(list)
    for key, gene in recorded.gene_of.items():
        keys_of[gene].append(key)
    reverse: dict[str, list[list[str]]] = defaultdict(list)
    for hit in recorded.reverse:
        reverse[hit[0]].append(hit)
    forward = recorded.forward(category)
    rows = []
    for gene in sorted(found):
        row = found[gene]
        status = "tp" if gene in truth else "fp"
        cause = detail = ""
        name = genes.get(gene, {}).get("Name", "")
        if status == "fp":
            info = genes.get(gene, {})
            hgnc = member_hgnc.get(row[2], set())
            siblings = tuple(
                genes.get(other, {}).get("cds_exons", 0)
                for other in sorted(truth)
                if own_hgnc.get(other, set()) & hgnc
            )
            extra = Extra(
                listed=gene in truth_list,
                other_category=",".join(
                    sorted(cat for cat, held in other_lists.items() if gene in held)
                ),
                single_exon=info.get("cds_exons", 0) == 1,
                siblings=siblings,
                has_source=bool(info.get("source_id")),
            )
            cause = false_cause(extra)
            detail = f"cds_exons={info.get('cds_exons', 0)}"
        rows.append((status, cause, gene, name, row[2], row[3], row[7], detail))
    for gene in sorted(missed):
        evidence, rival = gene_evidence(
            gene,
            keys_of.get(gene, []),
            genes.get(gene, {}).get("proteins", 0) > 0,
            forward,
            reverse,
            members_of,
            member_hgnc,
            own_hgnc.get(gene, set()),
            settings,
        )
        evidence.recovered = recovered.get(gene)
        evidence.plastid = gene in before and gene not in found
        cause = miss_cause(evidence, settings.near_tie)
        detail = ""
        if rival and cause in ("near_tie", "outscored"):
            detail = f"top={reference_names.get(rival, rival)}"
            if evidence.reverse_top is not None:
                detail += f" {evidence.reverse_top:g} vs {evidence.reverse_member:g}"
        rows.append(("fn", cause, gene, truth_list[gene][0], "", "", "", detail))
    return rows


def unmapped(
    truth_ids: dict[str, set[str]],
    listed_ids: set[str],
    annotated_ids: set[str],
    scope: set[str] | None,
) -> list[tuple]:
    """Return the curated source IDs that the list leaves without a gene.

    scope limits the IDs to the bundle's own taxon. An ID the annotation
    holds on a gene the list lacks is told apart from one it lacks.
    """
    rows = []
    for source_id in sorted(truth_ids):
        if scope is not None and source_id not in scope and truth_ids[source_id]:
            continue
        if source_id in listed_ids:
            continue
        cause = "id_mapping" if source_id not in annotated_ids else "unlisted"
        detail = ",".join(sorted(truth_ids[source_id]))
        rows.append(("unmapped", cause, source_id, "", "", "", "", detail))
    return rows


def summarize(rows: list[tuple]) -> tuple[list[tuple], list[tuple]]:
    """Sum the gene rows of every species file.

    Each row starts with species and bundle and then follows RESULT_HEADER.
    Return the summary rows and the cause rows.
    """
    counts: dict[tuple, Counter] = defaultdict(Counter)
    causes: Counter = Counter()
    for species, bundle, arm, reference, category, status, cause, *_ in rows:
        counts[(species, bundle, category, arm, reference)][status] += 1
        if cause:
            causes[(species, category, arm, status, cause)] += 1
    order = {name: number for number, name in enumerate(SPECIES)}
    summary = []
    for key in sorted(
        counts,
        key=lambda key: (order.get(key[0], 99), CATEGORIES.index(key[2]), key[3]),
    ):
        count = counts[key]
        scores = Scores(count["tp"], count["fp"], count["fn"])
        summary.append(
            key
            + (
                count["tp"] + count["fn"],
                count["tp"] + count["fp"],
                count["tp"],
                count["fp"],
                count["fn"],
                count["unmapped"],
                fraction(scores.precision),
                fraction(scores.recall),
                fraction(scores.f1),
            )
        )
    cause_rows = [
        key + (number,)
        for key, number in sorted(
            causes.items(),
            key=lambda item: (order.get(item[0][0], 99), item[0][1:], -item[1]),
        )
    ]
    return summary, cause_rows


SUMMARY_HEADER = (
    "species",
    "bundle",
    "category",
    "arm",
    "reference",
    "truth",
    "predicted",
    "tp",
    "fp",
    "fn",
    "unmapped",
    "precision",
    "recall",
    "f1",
)
CAUSE_HEADER = ("species", "category", "arm", "status", "cause", "genes")
