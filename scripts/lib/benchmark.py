# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the scanpy symbol rules with the lists.

scripts/benchmark.py describes the rules, the passes, and the output.
"""

import re
from collections import Counter
from functools import cache
from pathlib import Path

from .build import (
    GENE_TYPES,
    GTF_BIOTYPE,
    GTF_ID,
    GTF_NAME,
    gff3_gene,
    primary_seqids,
    target_gene,
)
from .common import ROOT, load_manifest, local_path, read_lines, read_tsv

BUNDLES = ROOT / "bundles"
RETRO = ROOT / "retro"
OUT = ROOT / "benchmark"
SPECIES = ROOT / "survey" / "species.tsv"

# The rules of the scanpy tutorial.
RULES = {
    "mito": r"^MT-",
    "ribosomal": r"^RP[SL]",
    "hemoglobin": r"^HB[^(P)]",
}
VARIANTS = ("literal", "insensitive")
PATTERNS = {
    (category, variant): re.compile(rule, 0 if variant == "literal" else re.I)
    for category, rule in RULES.items()
    for variant in VARIANTS
}

# The kinds of gene names and their patterns. IDs and placeholders come
# first. Gene symbols come last, split by case.
KINDS = [
    # A name for a kind of gene or for no knowledge, such as tRNA, ncRNA,
    # snoRNA, unk, and hypothetical protein. Case matters, because trnA is
    # the chloroplast tRNA-Ala gene. Specific RNA names such as 5S_rRNA and
    # Y_RNA stay names. UNK is also the HGNC symbol of a zinc finger gene.
    # name_kind gives an HGNC symbol its own kind.
    (
        "placeholder",
        re.compile(
            r"^(t|r|nc|sn|sno|lnc|mi)RNA$|^(unk|Unk|UNK)$"
            r"|(?i:hypothetical|uncharacteri[sz]ed|unknown)"
        ),
    ),
    # FlyBase names of RNA genes without a symbol. The type of RNA and a CR
    # annotation ID, such as lncRNA:CR46535, 5SrRNA:CR33452, and
    # 5.8SrRNA-Psi:CR45863.
    ("systematic_id", re.compile(r"^[A-Za-z0-9.()-]+:CR[0-9]+$")),
    # LOC and a gene ID of five or more digits, as RefSeq names a gene
    # without a symbol. LOC1 is the symbol of a yeast gene.
    ("loc", re.compile(r"^LOC[0-9]{5,}$")),
    # Clone and ORF names, such as zgc:114188, si:ch211-1a2, unm_sa911,
    # MGC108497, 1110002E22Rik, orf116-a, C1orf43, and c9_10h17orf75.L.
    # Human clone names such as RP11-400G3.5, CTC-575C13.4, GS1-600G8.3,
    # and LL22NC01-81G9.3 name a clone and a gene on it. CXorf38 and
    # CXHXorf38 name ORFs of the X chromosome. DKFZp451B082 names a DKFZ
    # clone. M5C1000I18Rik names a RIKEN clone.
    (
        "clone_or_orf",
        re.compile(
            r"^(zgc|si|wu|im|sb|sc|cabz|ch|mgc|dkey|xb-gene|zmp|gb):|^unm_"
            r"|^MGC[0-9]|^orf|[0-9]orf[0-9]|[0-9CH][XY]orf[0-9]|^ymf[0-9]"
            r"|^[0-9A-Z][0-9A-Z]{5,}Rikl?[0-9]*$|^DKFZp[0-9]+[A-Z][0-9]+"
            r"|^(RP[0-9]+|CT[ABCD]|GS1|CH[0-9]+|LL[0-9XY]+NC[0-9]+)-[0-9A-Z]+\.[0-9]+$",
            re.I,
        ),
    ),
    # tRNA and rRNA names of the nucleus or an organelle, such as trnC(gca),
    # trnfM, TrnE, TRND, tRNA-Ser, trnav-uac, Trnal-uaa1, Trnad-guc-2,
    # trnastop-uca, TRN-GTT5-1, n-TEttc1, n-R5s209, F56C11.t1, tM(CAU)Q1,
    # rrn16, rrnL, rrl, rnl-i1, 26rrn, 12S rRNA, 21S_RRNA, 5S_rRNA, and
    # SSU_rRNA_eukarya. Case and the rRNA sizes matter. Symbols such as
    # TRNT1, trnau1ap, TNRC6A, rrn3, rrs1, and rnls stay symbols.
    (
        "trna_rrna",
        re.compile(
            r"^[Tt]rn[a-z]?[A-Z]|^[Tt][Rr][Nn][Aa]([A-Za-z]|stop|sec|STOP|SEC)-[A-Za-z]{3}[0-9]*(-[0-9]+)?$"
            r"|^tRNA|^tnr[A-Z]\(|^TRN[A-Z]([(-]|$)|^t[A-Z]\(|^TR[A-Z]-[ACGTN]{3}[0-9]+-[0-9]+$"
            r"|^n-T[A-Z][a-z]{3}[0-9]+$|^n-R5[0-9.]*s[0-9]+$|^[A-Z0-9]+\.t[0-9]+$"
            r"|^(rrn(4\.5|5|5S|5\.8|12|16|18|23|26|28|L|S)|rrl|rrs|rns|rnl)([-_ (]|$)"
            r"|^[0-9]+rrn$|^[0-9.]+S[ _]?[rR][rR][nN][aA]|_[rR][rR][nN][aA](_[A-Za-z]|$)"
        ),
    ),
    # Rfam names of RNA families, such as snosnR60_Z15, snoZ279_R105_R108,
    # SNORD53_SNORD92, ACEA_U3, Plant_U3, Hammerhead_HH9, SOX2OT_exon1,
    # MIAT_exon5_1, and ZEB2_AS1_1. Annotations across many clades share
    # them. Locus tags such as Tb09_snoRNA_0127 stay locus tags.
    (
        "rna_family",
        re.compile(
            r"^sno[A-Za-z]*[0-9]+[a-z]?(_[A-Za-z]*[0-9]+[a-z]?)+$|^sno_[A-Z]+[0-9]+$"
            r"|^SNORD[0-9]+_SNORD[0-9]+$|^[A-Za-z]+_U3$|^Hammerhead_HH[0-9]+$"
            r"|^[A-Za-z0-9]+_(exon[0-9]+|AS[0-9])(_[0-9]+)?$"
        ),
    ),
    # A symbol and a copy number, such as Nad4L_1 and RPL7_2.
    ("copy_suffix", re.compile(r"^[A-Za-z][A-Za-z0-9]{1,7}_[0-9]{1,2}$")),
    # Locus tags. A prefix, an underscore, and a part with a digit, such as
    # VCUG_00003, KEG89_t01, AAIO29_mgp1, HAN_1g123, PAS_chr2-1_0683, and
    # CAALFM_C102330CA.
    (
        "locus_tag",
        re.compile(
            r"^[A-Za-z][A-Za-z0-9]*(_[A-Za-z0-9-]+)*_[A-Za-z]*[0-9][A-Za-z0-9.]*$"
        ),
    ),
    # Systematic IDs without an underscore. A run of five digits, such as
    # KNAG0A03030, NCU01800, and AI182371, but not LINC00261. Two letters, or
    # four or more capitals, and four digits, such as Bm3456, CG1234,
    # CNBC1930, and KIAA0040. Yeast and mouse symbols such as TIF4631 and
    # Olfr1289 have three letters or lowercase. Worm sequence names, such as
    # B0001.4, F12A3.4, Y54E10A.1, and 170F8.7. Names with two dots, such as
    # Tb927.2.4890. The genes of a mito record named after the species, such
    # as CaalfMt44 and ChcroMp51. Leishmania genes such as LmjF27.1470.
    # PomBase RNA genes such as SPOM_SPNCRNA.2000 count too. Their
    # underscore follows the species prefix. SPAC11E3.02c and SPCC306.02c_2
    # are PomBase systematic IDs. D7Ertd443e is an MGI DNA segment.
    (
        "systematic_id",
        re.compile(
            r"^(?!LINC[0-9])(.*[0-9]{5,}|([A-Z]{2}|[A-Z][a-z]|[A-Z]{4,})[0-9]{4}|CG[0-9]{3,}$|KIAA[0-9])"
            r"|^([A-Z]{1,2}[0-9]{2,}[A-Z]?[0-9]*[A-Z]?|[0-9]+[A-Z][0-9]+)\.[0-9]+[a-z]?$"
            r"|^[A-Za-z]+[0-9][A-Za-z0-9]*(\.[A-Za-z]*[0-9][A-Za-z0-9]*){2,}$"
            r"|^[A-Z][a-z]{3,4}(Mt|Mp|Mr)[0-9]{2,}$"
            r"|^SP(AC|BC|CC|AP|BP|CP|MIT|NCRNA|SNORNA|SNRNA|RRNA|TRNA)[A-Z0-9]*\.[0-9]"
            r"|^D([0-9]{1,2}|X|Y)[A-Z][a-z]+[0-9]+e?$"
            r"|SPNCRNA\.[0-9]+$|^[A-Z][a-z]{2}[A-Z][0-9]{2}\.[0-9]{4}$"
        ),
    ),
    # MT- and the gene, as HGNC names the mito genes. FlyBase writes mt:.
    ("mt_prefix", re.compile(r"^MT[-:]", re.I)),
    # A species prefix and a worm-style name, such as Cbr-rpl-4.
    ("species_prefix", re.compile(r"^[A-Z][a-z]{2}-[a-z]+-[0-9]")),
    # Worm style. Lowercase letters, a hyphen, and a number, such as rpl-15.
    ("worm_style", re.compile(r"^[a-z]{2,5}-[0-9]+(\.[0-9]+)?$")),
    # All letters uppercase, such as RPL13A, ND4L, and CYTB.
    ("uppercase", re.compile(r"^[A-Z][A-Z0-9-]*$")),
    # A capital, then lowercase, such as Rpl13a and Hba-a1.
    ("capitalized", re.compile(r"^[A-Z][a-z0-9.-]*$")),
    # All letters lowercase but a .L or .S suffix, such as rpl13a, rpl9.L,
    # hbae1.1, and hrh4.b2.
    ("lowercase", re.compile(r"^[a-z][a-z0-9-]*(\.[a-z0-9]+)*(\.[LS])?$")),
    # Mixed case, such as RpL13A, mRpL3, rpsO, and nad4L.
    ("mixed_case", re.compile(r"^[A-Za-z][A-Za-z0-9.-]*$")),
    # Free text. A space or a question mark, such as 5S ribosomal RNA,
    # PDH-E1 BETA, Sox8/9/10 (SOX9), and mapk12 (provisional).
    ("free_text", re.compile(r"[\s?]")),
]


@cache
def hgnc_symbols() -> frozenset[str]:
    """Return every approved HGNC symbol of the hgnc_complete_set resource."""
    entry = load_manifest()["resources"]["hgnc_complete_set"]
    if not local_path(entry).exists():
        raise FileNotFoundError(
            f"{local_path(entry)} is missing. Run scripts/download.py --resources."
        )
    lines = read_lines(entry)
    header = next(lines).rstrip("\n").split("\t")
    symbol, status = header.index("symbol"), header.index("status")
    rows = (line.rstrip("\n").split("\t") for line in lines)
    return frozenset(row[symbol] for row in rows if row[status] == "Approved")


@cache
def hgnc_lower() -> frozenset[str]:
    """Return every approved HGNC symbol in lowercase."""
    return frozenset(symbol.lower() for symbol in hgnc_symbols())


def name_kind(gene_id: str, name: str) -> str:
    """Return the kind of a gene's name.

    The kinds of KINDS are tried in order, and the first that matches wins.
    A name none matches is an irregular symbol, such as 14-3-3ε, 5-HT1A,
    Su(var)2-HP2, cd80/86, and APOBEC3A_B. An approved HGNC symbol is
    usable in any case. One that the regexes call unusable is an
    hgnc_symbol, such as KIAA0825, C9orf72, c9orf72, and UNK. A placeholder
    keeps its kind unless its case matches the symbol. unk and Unk stay
    placeholders. UNK is a symbol.
    """
    if not name:
        return "empty"
    if name == gene_id:
        return "gene_id"
    kind = "irregular"
    for label, pattern in KINDS:
        if pattern.search(name):
            kind = label
            break
    if kind in USABLE:
        return kind
    if name in hgnc_symbols():
        return "hgnc_symbol"
    if kind != "placeholder" and name.lower() in hgnc_lower():
        return "hgnc_symbol"
    return kind


# The kinds of name that a symbol regex can use. A placeholder, an ID, and a
# clone or ORF name do not count.
USABLE = {
    "hgnc_symbol",
    "trna_rrna",
    "rna_family",
    "free_text",
    "copy_suffix",
    "mt_prefix",
    "species_prefix",
    "worm_style",
    "uppercase",
    "capitalized",
    "lowercase",
    "mixed_case",
    "irregular",
}

# Pseudogene names such as RPL13AP17, RPLP0P2, and Rpl13a-ps1.
PSEUDO_NAME = re.compile(r"([0-9][A-Z]?|P[0-9])P[0-9]+$|-ps[0-9]*$", re.I)
# Antisense, divergent, intronic, and overlapping transcripts.
ANTISENSE = re.compile(r"-(AS|DT|IT|OT)[0-9]*$|-antisense", re.I)
# Two gene names joined by a hyphen, such as RPL17-C18orf32.
READTHROUGH = re.compile(r"^[^-]+-[^-]{3,}$")
# Paralogs and retrogenes named after a family, such as Rpl35rt and Rpl27l2.
LIKE = re.compile(r"^RP[SL][0-9A-Z]*?(L[0-9]*|RT|RG[0-9]*|LIKE[0-9]*)$", re.I)
KINASE = re.compile(r"^RPS6K", re.I)

GENE_HEADER = ("category", "variant", "side", "group", "gene_id", "symbol", "biotype")
LIST_HEADER = (
    "bundle",
    "clade",
    "category",
    "genes",
    "pseudogenes",
    "named",
    "literal",
    "insensitive",
    "retro",
    "retro_matched",
)


def is_pseudogene(biotype: str) -> bool:
    """Return whether a biotype names a pseudogene, as the library does."""
    return "pseudogene" in biotype.lower()


def symbol(gene_id: str, name: str) -> str:
    """Return the var_name a count matrix gives a gene.

    Cell Ranger and most others use the name and fall back to the ID.
    """
    return name or gene_id


def named(gene_id: str, name: str) -> bool:
    """Return whether a gene has a symbol that a rule could match."""
    return name_kind(gene_id, name) in USABLE


def matches(category: str, variant: str, name: str) -> bool:
    return bool(PATTERNS[category, variant].search(name))


def regex_group(name: str, organelle: bool) -> str:
    """Name the kind of gene a rule matches outside the list.

    organelle says the gene lies on the mito or plastid sequence.
    """
    if organelle:
        return "organelle"
    if PSEUDO_NAME.search(name):
        return "pseudogene_name"
    if ANTISENSE.search(name):
        return "antisense"
    if READTHROUGH.match(name):
        return "readthrough"
    if KINASE.match(name):
        return "kinase"
    if LIKE.match(name):
        return "like"
    return "other"


def list_group(category: str, variant: str, gene_id: str, name: str) -> str:
    """Name the reason a rule misses a member of the list."""
    if not named(gene_id, name):
        return "unnamed"
    if variant == "literal" and matches(category, "insensitive", name):
        return "case"
    return "other"


def clades() -> dict[str, str]:
    """Return the clade of each species of survey/species.tsv.

    The keys are the species taxid and the species name.
    """
    if not SPECIES.exists():
        return {}
    table = {}
    for row in read_tsv(SPECIES):
        table[row[0]] = table[row[1]] = row[2]
    return table


def clade(ref: dict, table: dict[str, str]) -> str:
    """Return the clade of a reference.

    A subspecies such as Canis lupus familiaris falls back to its species.
    """
    found = table.get(str(ref.get("taxid")))
    if found is None:
        found = table.get(" ".join(ref.get("organism", "").split()[:2]), "")
    return found


def members(bundle: str, category: str) -> list[list[str]]:
    """Return the rows of a list, or none when the bundle lacks it."""
    path = BUNDLES / bundle / f"{category}.tsv"
    return read_tsv(path) if path.exists() else []


def retro_calls(bundle: str, category: str) -> set[str]:
    """Return the members of a list that retro.py calls retrocopies."""
    path = RETRO / bundle / f"{category}.tsv"
    if not path.exists():
        return set()
    return {row[0] for row in read_tsv(path) if row[-1] in ("processed", "partial")}


def list_rows(bundle: str, ref: dict, table: dict[str, str]) -> list[tuple]:
    """Return one row for each rule category of a bundle's lists.

    The counts after genes leave out pseudogenes by biotype.
    """
    rows = []
    for category in RULES:
        genes = members(bundle, category)
        if not genes:
            continue
        kept = [row for row in genes if not is_pseudogene(row[2])]
        retro = retro_calls(bundle, category)
        hits = {
            variant: {
                row[0] for row in kept if matches(category, variant, symbol(*row[:2]))
            }
            for variant in VARIANTS
        }
        rows.append(
            (
                bundle,
                clade(ref, table),
                category,
                len(genes),
                len(genes) - len(kept),
                sum(named(*row[:2]) for row in kept),
                len(hits["literal"]),
                len(hits["insensitive"]),
                len(retro & {row[0] for row in kept}),
                len(retro & hits["insensitive"]),
            )
        )
    return rows


def has_annotation(ref: dict) -> bool:
    return local_path(ref["files"]["annotation"]).exists()


def gene_table(ref: dict) -> dict[str, tuple[str, str, str]]:
    """Return the name, biotype, and sequence of every gene of an annotation.

    The genes come out as build.py reads them. Curated bundles keep only
    the primary assembly and the organelles.
    """
    files = ref["files"]
    primary: set[str] | None = None
    if ref["members"] != "blast" and "assembly_report" in files:
        report = local_path(files["assembly_report"])
        if report.exists():
            primary = primary_seqids(report)
            primary |= {ref.get("mito"), ref.get("plastid")} - {None}
    genes: dict[str, tuple[str, str, str]] = {}
    for line in read_lines(files["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) < 9 or (primary is not None and field[0] not in primary):
            continue
        seqid, kind, attributes = field[0], field[2], field[8]
        gene_id = target_gene(kind, attributes)
        if not gene_id and attributes.startswith('gene_id "'):
            gene_id = GTF_ID.search(attributes).group(1)
            name, biotype, _ = genes.get(gene_id, ("", "", ""))
            if not name and (match := GTF_NAME.search(attributes)):
                name = match.group(1)
            if not biotype and (match := GTF_BIOTYPE.search(attributes)):
                biotype = match.group(1)
            genes[gene_id] = (name, biotype, seqid)
        elif gene_id:
            genes.setdefault(gene_id, ("", "", seqid))
        elif kind in GENE_TYPES:
            gene_id, name, biotype = gff3_gene(attributes, True)
            genes.setdefault(gene_id, (name, biotype, seqid))
    return genes


def universe_rows(bundle: str, ref: dict) -> list[tuple]:
    """Return every gene a rule or a list marks in a bundle's annotation.

    Pseudogenes by biotype are left out on both sides. side is both,
    regex, or list. group says why a gene lies on one side only.
    """
    genes = gene_table(ref)
    organelles = {ref.get("mito"), ref.get("plastid")} - {None}
    rows = []
    for category in RULES:
        listed = {row[0]: row for row in members(bundle, category)}
        if not listed:
            continue
        retro = retro_calls(bundle, category)
        kept = {
            gene_id: value
            for gene_id, value in genes.items()
            if not is_pseudogene(value[1])
        }
        # A list gene missing from the table still counts, with its own fields.
        for gene_id, row in listed.items():
            if gene_id not in genes and not is_pseudogene(row[2]):
                kept[gene_id] = (row[1], row[2], "")
        for variant in VARIANTS:
            for gene_id, (name, biotype, seqid) in kept.items():
                var_name = symbol(gene_id, name)
                hit = matches(category, variant, var_name)
                if gene_id in listed:
                    if hit:
                        side, group = "both", "retro" if gene_id in retro else ""
                    else:
                        side = "list"
                        group = list_group(category, variant, gene_id, name)
                elif hit:
                    side, group = "regex", regex_group(var_name, seqid in organelles)
                else:
                    continue
                rows.append(
                    (category, variant, side, group, gene_id, var_name, biotype)
                )
    return rows


SUMMARY_COUNTS = (
    "both",
    "regex",
    "list",
    "regex_pseudogene_name",
    "regex_antisense",
    "regex_readthrough",
    "regex_kinase",
    "regex_like",
    "regex_organelle",
    "regex_other",
    "list_unnamed",
    "list_case",
    "list_other",
    "both_retro",
)
SUMMARY_HEADER = ("bundle", "clade", "category", "variant", *SUMMARY_COUNTS)


def summarize(bundle: str, clade_name: str, path: Path) -> list[tuple]:
    """Count the sides and groups of one bundle's gene file."""
    counts: Counter = Counter()
    keys = set()
    for category, variant, side, group, *_ in read_tsv(path):
        keys.add((category, variant))
        counts[category, variant, side] += 1
        if group:
            counts[category, variant, f"{side}_{group}"] += 1
    return [
        (
            bundle,
            clade_name,
            category,
            variant,
            *(counts[category, variant, name] for name in SUMMARY_COUNTS),
        )
        for category, variant in sorted(keys)
    ]
