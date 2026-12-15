# SPDX-License-Identifier: GPL-3.0-or-later
"""Write the member snapshots of curated sources and blast bundles.

scripts/members.py describes each source and the BLAST search.
"""

import gzip
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqRecord import SeqRecord

from .build import GENE_TYPES, gff3_gene
from .common import (
    ERRORS,
    ROOT,
    TRUTH_HEADER,
    local_path,
    read_lines,
    read_tsv,
    truth_path,
    truth_row,
    write_tsv,
)

# The family in a UniProt protein name. uL1m and eS31 are two.
RIBOSOMAL_FAMILY = re.compile(
    r"(?:(?:Small|Large) ribosomal subunit protein|Ubiquitin-ribosomal protein)"
    r" ([a-z]{1,2}[SL][0-9]+[a-z]?|P[0-3]|RACK1)\b(?!-)"
)
HGNC_ID = re.compile(r"HGNC:[0-9]+")
AGI = re.compile(r"AT[1-5CM]G[0-9]{5}", re.IGNORECASE)
PROTEIN_CODING = "gene with protein product"
GENE_ID = re.compile(r"GeneID:[0-9]+")
READTHROUGH = re.compile(r"description=[^;]* readthrough(;|$)")
PROTEIN_ID = re.compile(r"protein_id=[^;]+")
# The version of an Ensembl stable ID such as the .2 of ENSG00000198888.2.
# The mouse strain IDs of the Mouse Genomes Project, such as
# MGP_PahariEiJ_G0012678.1, have underscores in their prefix.
# Gene IDs such as SPAC212.11 of PomBase keep their dot.
STABLE_VERSION = re.compile(r"^([A-Za-z][A-Za-z_]*[0-9]{6,})\.[0-9]+$")
EVALUE = "1e-5"
# A member can hit every protein of a gene. The forward search keeps more.
FORWARD_TARGETS = "250"
# In-paralogs align over at least this share of the member.
PARALOG_COVERAGE = 0.7
# A non-member within this share of the best member score is a near rival.
NEAR_TIE = 0.9
# A hit within this many residues of a shared part lies within it.
SLACK = 10
# InParanoid asks each aligned span to reach half of its protein. The
# aligned residues must reach a quarter.
INPARANOID_SPAN = 0.5
INPARANOID_ALIGNED = 0.25
# OMA asks the shorter aligned span to exceed this share of the longer
# protein.
OMA_LENGTH = 0.61
REVERSE_TARGETS = "50"
BLAST_FIELDS = "6 qseqid sseqid pident length evalue bitscore qstart qend sstart send"


def number(identifier: str) -> int:
    """Return the number of an ID such as HGNC:4823."""
    return int(identifier.split(":")[-1])


def hgnc_group_members(manifest: dict, groups: list[int]) -> list[dict]:
    """Return the HGNC records of the members of some gene groups.

    Each group is the saved answer of the HGNC REST API in raw/.
    """
    records = []
    for group in groups:
        path = local_path(manifest["resources"][f"hgnc_group_{group}"])
        records += json.loads(path.read_text(encoding="utf-8"))["response"]["docs"]
    return records


def hgnc_members(records: list[dict]) -> list[tuple[str, str, str]]:
    """Return hgnc_id, symbol, and locus_type of every group member."""
    members = {}
    for record in records:
        members.setdefault(
            record["hgnc_id"],
            (record["hgnc_id"], record["symbol"], record["locus_type"]),
        )
    return [members[key] for key in sorted(members, key=number)]


def mgi_members(records: list[dict]) -> list[tuple[str, str]]:
    """Return every pair of an MGI ID and the HGNC ID it comes from."""
    pairs = {
        (mgi, record["hgnc_id"])
        for record in records
        for mgi in record.get("mgd_id", [])
    }
    return sorted(pairs, key=lambda pair: (number(pair[0]), number(pair[1])))


def alliance_members(
    orthology: Path, taxids: set[int], members: set[str]
) -> list[tuple]:
    """Return the orthologs of members in some species."""
    taxa = {f"NCBITaxon:{taxid}" for taxid in taxids}
    rows = set()
    with gzip.open(orthology, "rt", encoding="utf-8", errors=ERRORS) as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("Gene1ID"):
                continue
            field = line.rstrip("\n").split("\t")
            if field[0] in members and field[6] in taxa:
                human, other, best, rev = field[0], field[4], field[11], field[12]
            elif field[4] in members and field[2] in taxa:
                human, other, best, rev = field[4], field[0], field[12], field[11]
            else:
                continue
            prefix = other.split(":")[0]
            # MGI IDs keep their prefix. The others drop it.
            gene = other if prefix == "MGI" else other[len(prefix) + 1 :]
            rows.add((gene, human, field[9], field[10], best, rev))
    return sorted(rows, key=lambda row: "\t".join(row))


def alliance_truth(rows: list[tuple]) -> list[tuple]:
    """Return the ground truth rows of Alliance orthologs.

    A row from with_complexes ends in its complex. A complex member
    without an ortholog has no human member.
    """
    found = []
    for gene, human, match, out_of, best, rev, *rest in rows:
        complex_id = rest[0] if rest else ""
        evidence = "alliance" if human else "complex_portal"
        found.append(
            truth_row(
                gene,
                human,
                evidence,
                algorithms_match=match,
                out_of_algorithms=out_of,
                is_best_score=best,
                is_best_rev_score=rev,
                complex=complex_id,
            )
        )
    return found


def xlsx_rows(path: Path, sheet: str) -> list[list[str]]:
    """Return the cells of one sheet of a workbook as rows of strings.

    A missing cell is an empty string. Only the standard library is used.
    """
    ns = {
        "m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
        "p": "http://schemas.openxmlformats.org/package/2006/relationships",
    }
    with zipfile.ZipFile(path) as book:
        shared = []
        if "xl/sharedStrings.xml" in book.namelist():
            root = ElementTree.fromstring(book.read("xl/sharedStrings.xml"))
            for item in root.findall("m:si", ns):
                shared.append(
                    "".join(t.text or "" for t in item.iter(f"{{{ns['m']}}}t"))
                )
        workbook = ElementTree.fromstring(book.read("xl/workbook.xml"))
        rels = ElementTree.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        target = {
            rel.get("Id"): rel.get("Target")
            for rel in rels.findall("p:Relationship", ns)
        }
        for entry in workbook.find("m:sheets", ns):
            if entry.get("name") == sheet:
                rid = entry.get(f"{{{ns['r']}}}id")
                break
        else:
            raise KeyError(f"{path.name} has no sheet {sheet}")
        name = target[rid].lstrip("/")
        name = name if name.startswith("xl/") else f"xl/{name}"
        root = ElementTree.fromstring(book.read(name))
    rows = []
    for row in root.iter(f"{{{ns['m']}}}row"):
        cells: dict[int, str] = {}
        for cell in row.findall("m:c", ns):
            letters = re.match(r"[A-Z]+", cell.get("r")).group()
            column = 0
            for letter in letters:
                column = column * 26 + ord(letter) - 64
            kind = cell.get("t")
            if kind == "inlineStr":
                text = "".join(t.text or "" for t in cell.iter(f"{{{ns['m']}}}t"))
            else:
                value = cell.find("m:v", ns)
                text = value.text if value is not None and value.text else ""
                if kind == "s" and text:
                    text = shared[int(text)]
            cells[column - 1] = text.strip()
        width = max(cells, default=-1) + 1
        rows.append([cells.get(i, "") for i in range(width)])
    return rows


def uniprot_families(manifest: dict) -> dict[str, set[str]]:
    """Return the HGNC IDs of each ribosomal protein family of human.

    UniProt names human ribosomal proteins by the families of Ban et al.
    2014. "Large ribosomal subunit protein uL1m" is one such name.
    """
    lines = list(read_lines(manifest["resources"]["uniprot_ribosomal_human"]))
    families: dict[str, set[str]] = {}
    for line in lines[1:]:
        _, names, hgnc = line.rstrip("\n").split("\t")
        for family in set(RIBOSOMAL_FAMILY.findall(names)):
            families.setdefault(family, set()).update(HGNC_ID.findall(hgnc))
    return families


def after_header(rows: list[list[str]], first: str) -> list[list[str]]:
    """Return the rows after the first row whose first cell is first."""
    for number, row in enumerate(rows):
        if row and row[0] == first:
            return rows[number + 1 :]
    raise ValueError(f"no header row starts with {first}")


def complex_members(manifest: dict, complexes: list[str]) -> dict[str, str]:
    """Return the SGD ID and complex of each protein in some yeast complexes.

    Complex Portal lists the UniProt accessions of each complex. The SGD
    cross-references map them to SGD IDs. RNA members are left out.
    """
    resources = manifest["resources"]
    sgd = {}
    for line in read_lines(resources["sgd_dbxref"]):
        field = line.rstrip("\n").split("\t")
        if len(field) > 4 and field[1] == "UniProtKB":
            sgd[field[0]] = field[4]
    genes = {}
    for line in read_lines(resources["complex_portal_yeast"]):
        field = line.rstrip("\n").split("\t")
        if field[0] in complexes:
            for member in field[4].split("|"):
                accession = member.split("(")[0]
                if accession in sgd:
                    genes[sgd[accession]] = field[0]
    return genes


def with_complexes(rows: list[tuple], genes: dict[str, str]) -> list[tuple]:
    """Return the ortholog rows of complex members. The members without one follow.

    Each row gains the complex of its gene.
    """
    kept = [row + (genes[row[0]],) for row in rows if row[0] in genes]
    paired = {row[0] for row in kept}
    kept += [
        (gene, "", "", "", "", "", genes[gene]) for gene in genes if gene not in paired
    ]
    return sorted(kept, key=lambda row: "\t".join(row))


def arabidopsis_genes(manifest: dict) -> dict[str, tuple[str, str]]:
    """Return the family and tables of each Arabidopsis ribosomal protein gene.

    Table S4 of Lan et al. 2022 lists the cytoplasmic ones. Its
    pseudogenes and fragments without an AGI code are left out. Table S5
    lists the mitochondrial ones in two pairs of columns. Supplementary
    Table 6 of Waltz et al. 2019 adds the mitochondrial ones it found.
    Lan names the family when both list a gene.
    """
    resources = manifest["resources"]
    lan = local_path(resources["lan2022_tables"])
    genes: dict[str, tuple[str, str]] = {}
    family = ""
    for row in after_header(xlsx_rows(lan, "S4"), "New Family Name"):
        row += [""] * 3
        family = row[0] or family
        if row[1] != "pseudogene" and (match := AGI.match(row[2])):
            genes[match.group().upper()] = (family, "Lan2022 S4")
    for column in (0, 3):
        family = ""
        for row in after_header(xlsx_rows(lan, "S5"), "New name"):
            row += [""] * 5
            family = row[column] or family
            if match := AGI.match(row[column + 1]):
                genes[match.group().upper()] = (family, "Lan2022 S5")
    waltz = local_path(resources["waltz2019_tables"])
    for row in after_header(xlsx_rows(waltz, "Supp Table 6"), "AGI"):
        row += [""] * 3
        if (match := AGI.match(row[0])) and row[2]:
            agi = match.group().upper()
            family, tables = genes.get(agi, (row[2], ""))
            tables = ", ".join(filter(None, [tables, "Waltz2019 T6"]))
            genes[agi] = (family, tables)
    return {
        agi: (re.sub(r" *\(.*\)$", "", family), tables)
        for agi, (family, tables) in genes.items()
    }


def arabidopsis_members(manifest: dict, members: set[str]) -> list[tuple]:
    """Return each Arabidopsis gene whose family has a human member.

    Each pair of a gene and a human member of its family gets a row.
    """
    families = uniprot_families(manifest)
    rows = set()
    for agi, (family, tables) in arabidopsis_genes(manifest).items():
        for hgnc_id in families.get(family, set()) & members:
            rows.add((agi, hgnc_id, family, tables))
    return sorted(rows, key=lambda row: (row[0], number(row[1])))


def proteins(ref: dict) -> list[tuple[str, str, str]]:
    """Return the gene, protein ID, and sequence of each protein of a reference.

    A sequence that repeats within one gene is kept once. Stop codons are
    removed. Most sources mark them with "*". GHOST KH marks them with
    "+".

    The gene IDs match those of build.py. RefSeq links a protein to its
    GeneID on the CDS lines of the GFF3. RefSeq readthrough genes are left
    out. Each fuses two genes and would outscore both of them.

    Ensembl names the gene in each header. GHOST names a transcript. Its
    gene is the part before ".v".
    """
    source = ref["annotation"]["source"]
    gene_of = {}
    if source == "RefSeq":
        readthrough = set()
        pairs = set()
        for line in read_lines(ref["files"]["annotation"]):
            field = line.rstrip("\n").split("\t")
            if len(field) < 9 or not (match := GENE_ID.search(field[8])):
                continue
            gene = match.group()[7:]
            if field[2] == "gene" and READTHROUGH.search(field[8]):
                readthrough.add(gene)
            elif field[2] == "CDS" and gene not in readthrough:
                if protein := PROTEIN_ID.search(field[8]):
                    pairs.add((protein.group()[11:], gene))
        gene_of = dict(sorted(pairs, key=lambda pair: "\t".join(pair)))

    def gene_name(header: str) -> str:
        words = header.split()
        first = words[0] if words else ""
        if source == "RefSeq":
            return gene_of.get(first, "")
        if source.startswith("Ensembl"):
            match = re.search(r"gene:[^ ]+", header)
            return STABLE_VERSION.sub(r"\1", match.group()[5:]) if match else ""
        return re.sub(r"\.v[0-9].*$", "", first, count=1)

    seen = set()
    found = []
    for header, sequence in SimpleFastaParser(read_lines(ref["files"]["proteins"])):
        gene = gene_name(header)
        sequence = re.sub(r"[*+]", "", sequence)
        if gene and sequence and (gene, sequence) not in seen:
            seen.add((gene, sequence))
            found.append((gene, header.split()[0], sequence))
    return found


def keyed(ref: dict) -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    """Return the proteins of a reference by key, and the gene and ID of each key."""
    target, gene_of, protein_of = {}, {}, {}
    for number, (gene, protein, sequence) in enumerate(proteins(ref)):
        key = f"p{number}"
        target[key], gene_of[key], protein_of[key] = sequence, gene, protein
    return target, gene_of, protein_of


def gene_residues(target: dict[str, str], gene_of: dict[str, str]) -> int:
    """Return the summed residues of the longest protein of each gene."""
    longest: dict[str, int] = {}
    for key, sequence in target.items():
        gene = gene_of[key]
        longest[gene] = max(longest.get(gene, 0), len(sequence))
    return sum(longest.values())


def proteome(ref: dict) -> dict[str, str]:
    """Return the longest protein of each gene of a reference."""
    best: dict[str, str] = {}
    for gene, _, sequence in proteins(ref):
        if len(sequence) > len(best.get(gene, "")):
            best[gene] = sequence
    return best


class Blast:
    """Run BLAST+ programs on protein sets in a scratch directory."""

    def __init__(self, work: Path) -> None:
        self.work = work
        self.bin = os.environ.get("BLAST_BIN", "")
        self.threads = os.environ.get("THREADS", "4")
        self.env = {**os.environ, "BLAST_USAGE_REPORT": "false"}

    def program(self, name: str) -> str:
        return str(Path(self.bin) / name) if self.bin else name

    def fasta(self, name: str, proteins: dict[str, str], ids=None) -> Path:
        path = self.work / f"{name}.fa"
        records = (
            SeqRecord(Seq(sequence), id=gene, description="")
            for gene, sequence in proteins.items()
            if ids is None or gene in ids
        )
        with open(path, "w", encoding="utf-8", errors=ERRORS) as handle:
            SeqIO.write(records, handle, "fasta-2line")
        return path

    def database(self, name: str, proteins: dict[str, str]) -> Path:
        path = self.work / name
        subprocess.run(
            [self.program("makeblastdb"), "-in", self.fasta(name, proteins)]
            + ["-dbtype", "prot", "-out", path],
            check=True,
            stdout=subprocess.DEVNULL,
            env=self.env,
        )
        return path

    def search(
        self,
        query: Path,
        database: Path,
        targets: str = REVERSE_TARGETS,
        dbsize: int | None = None,
    ) -> Iterator[list[str]]:
        result = subprocess.run(
            [self.program("blastp"), "-query", query, "-db", database]
            + ["-evalue", EVALUE, "-max_target_seqs", targets]
            + (["-dbsize", str(dbsize)] if dbsize else [])
            + ["-num_threads", self.threads, "-outfmt", BLAST_FIELDS],
            check=True,
            capture_output=True,
            text=True,
            env=self.env,
        )
        for line in result.stdout.splitlines():
            yield line.split("\t")


@dataclass(frozen=True)
class Rules:
    """The choices of reciprocal that scripts/accuracy.py compares.

    tie says who wins a tie for the best hit. With "paralog" the member
    wins an exact tie only when the non-member is its in-paralog.
    Otherwise the protein fails. With "member" the member always wins it.
    With "nonmember" the non-member wins it. tolerance widens the
    "paralog" rule to a non-member within that share of the member's
    bitscore.

    The defaults are the rules the snapshots use.

    coverage names a test of the best member hit. With "inparanoid" each
    aligned span must reach half of its protein. The aligned residues of
    each protein must also reach a quarter of it. With "oma" the shorter
    aligned span must exceed 61% of the longer protein. With None every
    hit passes.

    rank orders the hits of a protein. "bits" is the bitscore.
    "normalized" divides it by the score that the lengths of the two
    proteins predict. "distance" is the Kimura distance of the identity.
    A shorter distance ranks first.

    chimera drops a protein when another part of it hits a human protein.
    That protein shares no alignment with the member. The other part
    must reach CHIMERA_PART residues beyond the member hit.
    """

    tie: str = "paralog"
    tolerance: float = 0.0
    coverage: str | None = None
    rank: str = "bits"
    chimera: bool = False


# A chimera's other part reaches at least this many residues past the
# member hit.
CHIMERA_PART = 50
# The normalized rank fits its line to this share of the top hits of
# each length bin.
NORMALIZED_TOP = 0.05
NORMALIZED_BIN = 1000


def covered(rule: str, part: list[int], query_length: int, subject_length: int) -> bool:
    """Tell whether the HSPs of a pair cover enough of both proteins.

    part holds the first and last aligned residue of the query and the
    subject. It then holds the aligned residues of each.
    """
    first, last, start, end, query_aligned, subject_aligned = part
    query_span, subject_span = last - first + 1, end - start + 1
    if rule == "inparanoid":
        return (
            query_span >= INPARANOID_SPAN * query_length
            and subject_span >= INPARANOID_SPAN * subject_length
            and query_aligned >= INPARANOID_ALIGNED * query_length
            and subject_aligned >= INPARANOID_ALIGNED * subject_length
        )
    if rule == "oma":
        shorter = min(query_span, subject_span)
        return shorter > OMA_LENGTH * max(query_length, subject_length)
    raise ValueError(f"unknown coverage rule {rule}")


def kimura(pident: float) -> float:
    """Return the Kimura protein distance of a percent identity."""
    p = 1 - pident / 100
    inner = 1 - p - 0.2 * p * p
    return -math.log(inner) if inner > 0 else math.inf


def length_fit(
    hits: list[list[str]], target: dict[str, str], human: dict[str, str]
) -> tuple[float, float]:
    """Fit log10 bitscore to log10 of the product of the two lengths.

    The fit takes the top hits of each length bin as OrthoFinder does. It
    returns the slope and the intercept.
    """
    points = sorted(
        (
            math.log10(len(target[hit[0]]) * len(human[hit[1]])),
            math.log10(float(hit[5])),
        )
        for hit in hits
        if hit[0] in target and hit[1] in human and float(hit[5]) > 0
    )
    chosen = []
    for begin in range(0, len(points), NORMALIZED_BIN):
        group = sorted(points[begin : begin + NORMALIZED_BIN], key=lambda pt: -pt[1])
        chosen += group[: max(1, int(len(group) * NORMALIZED_TOP))]
    if len(chosen) < 2:
        return 0.0, 0.0
    mean_x = sum(x for x, _ in chosen) / len(chosen)
    mean_y = sum(y for _, y in chosen) / len(chosen)
    spread = sum((x - mean_x) ** 2 for x, _ in chosen)
    if spread == 0:
        return 0.0, mean_y
    slope = sum((x - mean_x) * (y - mean_y) for x, y in chosen) / spread
    return slope, mean_y - slope * mean_x


def ranking(rank: str, hits: list[list[str]], target, human):
    """Return a function that gives each hit its measure. Higher ranks first."""
    if rank == "bits":
        return lambda hit: float(hit[5])
    if rank == "distance":
        return lambda hit: -kimura(float(hit[2]))
    if rank == "normalized":
        slope, intercept = length_fit(hits, target, human)

        def normalized(hit: list[str]) -> float:
            if hit[0] not in target or hit[1] not in human:
                return float(hit[5])
            size = math.log10(len(target[hit[0]]) * len(human[hit[1]]))
            return float(hit[5]) / 10 ** (slope * size + intercept)

        return normalized
    raise ValueError(f"unknown rank {rank}")


def score(value: float) -> str:
    """Format a bitscore. A whole number gets no decimal point."""
    return str(int(value)) if value == int(value) else f"{value:.6g}"


def reciprocal(
    blast: Blast,
    members: dict[str, str],
    human: dict[str, str],
    human_db: Path,
    target: dict[str, str],
    target_db: Path,
    gene_of: dict[str, str] | None = None,
    dbsize: int | None = None,
    rules: Rules = Rules(),
) -> list[tuple]:
    """Return the target genes with a protein whose best human hit is a member.

    gene_of gives the gene of each target key. Without it each key is a
    gene. dbsize sizes the database of the first search. rules picks the
    tie, coverage, rank, and chimera rules. The default is the one the
    snapshots use.
    """
    query = blast.fasta("members", human, members)
    found = blast.search(query, target_db, FORWARD_TARGETS, dbsize)
    candidates = {hit[1] for hit in found}
    query = blast.fasta("candidates", target, candidates)
    hits = list(blast.search(query, human_db))
    measure = ranking(rules.rank, hits, target, human)
    # A member sorts before a non-member of the same rank. The non-member
    # then counts as a near rival. The "nonmember" tie rule turns it around.
    first = rules.tie != "nonmember"
    reverse = sorted(
        hits,
        key=lambda hit: (
            hit[0],
            -measure(hit),
            (hit[1] in members) != first,
            "\t".join(hit),
        ),
    )
    # The aligned part of each pair over all of its HSPs.
    parts: dict[tuple[str, str], list[int]] = {}
    for hit in reverse:
        if len(hit) < 10:
            continue
        a, b, c, d = (int(field) for field in hit[6:10])
        part = parts.setdefault((hit[0], hit[1]), [a, b, c, d, 0, 0])
        part[0], part[1] = min(part[0], a), max(part[1], b)
        part[2], part[3] = min(part[2], c), max(part[3], d)
        part[4] += b - a + 1
        part[5] += d - c + 1

    best = []
    seen = set()
    # The part of the member that each best hit covers.
    span: dict[str, tuple[int, int]] = {}
    top: dict[str, list[str]] = {}
    outside: dict[str, list[str]] = {}
    for hit in reverse:
        top.setdefault(hit[0], hit)
        if hit[1] not in members:
            outside.setdefault(hit[0], hit)
        if hit[0] not in seen and hit[1] in members:
            seen.add(hit[0])
            best.append(hit[:6] + top[hit[0]][1:2] + top[hit[0]][5:6])
            if len(hit) >= 10:
                span[hit[0]] = (int(hit[8]), int(hit[9]))

    # A non-member that comes close to the best member hit is a near rival.
    near: dict[str, str] = {}
    tied = set()
    for row in best:
        rival = outside.get(row[0])
        if row[1] == row[6] and rival:
            if float(rival[5]) >= NEAR_TIE * float(row[5]):
                near[row[0]] = rival[1]
            # A tie is judged by the measure that ranks the hits. Only a
            # bitscore takes a tolerance.
            if rules.rank == "bits":
                if float(rival[5]) >= (1 - rules.tolerance) * float(row[5]):
                    tied.add(row[0])
            elif measure(rival) >= measure(row):
                tied.add(row[0])
    rivals = {row[1] for row in best if row[1] != row[6] or row[0] in near}
    if rules.chimera:
        rivals |= {row[1] for row in best}
    paralogs: dict[tuple[str, str], float] = {}
    # The part of a member that a rival aligns to.
    shared: dict[tuple[str, str], tuple[int, int]] = {}
    if rivals:
        query = blast.fasta("rivals", human, rivals)
        for hit in blast.search(query, human_db):
            pair = (hit[0], hit[1])
            if len(hit) >= 10:
                low, high = shared.get(pair, (int(hit[6]), int(hit[7])))
                shared[pair] = (min(low, int(hit[6])), max(high, int(hit[7])))
            # A shared domain alone does not make two proteins in-paralogs.
            if int(hit[3]) < PARALOG_COVERAGE * len(human[hit[0]]):
                continue
            paralogs[pair] = max(paralogs.get(pair, float("-inf")), float(hit[5]))

    def chimeric(key: str, member: str) -> bool:
        """Tell whether another part of a protein hits an unrelated protein."""
        own = parts.get((key, member))
        if not own:
            return False
        for (query_key, other), part in parts.items():
            if query_key != key or other == member:
                continue
            if (member, other) in shared or (member, other) in paralogs:
                continue
            beyond = max(0, own[0] - part[0]) + max(0, part[1] - own[1])
            if beyond >= CHIMERA_PART:
                return True
        return False

    kept: dict[str, tuple] = {}
    for key, member, pident, length, evalue, bits, top_gene, top_bits in best:
        paralog = ""
        # A near rival that is no in-paralog of the member explains a hit
        # within the part of the member they share.
        if key in near and (member, near[key]) not in paralogs:
            part = shared.get((member, near[key]))
            if part and key in span:
                start, end = span[key]
                if start >= part[0] - SLACK and end <= part[1] + SLACK:
                    continue
        # A member wins a tie only from its in-paralog. Human RPSA ties its
        # retrocopy RPSA2 and wins. A fragment that ties a member and an
        # unrelated protein fails.
        if rules.tie == "paralog" and key in tied:
            if (member, outside[key][1]) not in paralogs:
                continue
        known = key in target and member in human
        if rules.coverage and (key, member) in parts and known:
            lengths = len(target[key]), len(human[member])
            if not covered(rules.coverage, parts[(key, member)], *lengths):
                continue
        if rules.chimera and chimeric(key, member):
            continue
        if member != top_gene:
            pair_score = paralogs.get((member, top_gene))
            if pair_score is None or pair_score <= float(top_bits):
                continue
            paralog = score(pair_score)
        gene = gene_of[key] if gene_of else key
        if gene in kept and float(kept[gene][7]) >= float(bits):
            continue
        kept[gene] = (
            gene,
            key,
            member,
            members[member],
            pident,
            length,
            evalue,
            bits,
        ) + (top_gene, top_bits, paralog)
    return [kept[gene] for gene in sorted(kept)]


BLAST_HEADER = (
    "gene_id",
    "protein_id",
    "human_gene_id",
    "human_Name",
    "pident",
    "length",
    "evalue",
    "bitscore",
    "best_human_gene_id",
    "best_bitscore",
    "paralog_bitscore",
)
# The header of a snapshot searched against a curated reference.
REFERENCE_HEADER = tuple(
    column.replace("human", "reference") for column in BLAST_HEADER
)


def fasta(entry: dict) -> dict[str, str]:
    """Return the proteins of a FASTA file by the first word of each header."""
    proteins: dict[str, str] = {}
    for header, sequence in SimpleFastaParser(read_lines(entry)):
        if words := header.split():
            proteins[words[0]] = re.sub(r"[*+]", "", sequence)
    return proteins


def best_scores(blast: Blast, query: Path, database: Path) -> dict[str, float]:
    """Return the best bitscore of each query protein."""
    best: dict[str, float] = {}
    for hit in blast.search(query, database):
        best[hit[0]] = max(best.get(hit[0], float("-inf")), float(hit[5]))
    return best


def organelle_genes(ref: dict) -> dict[str, str]:
    """Return the genes on the mito and plastid sequences of a GFF3."""
    organelles = {ref.get("mito"), ref["plastid"]} - {None}
    genes = {}
    for line in read_lines(ref["files"]["annotation"]):
        field = line.rstrip("\n").split("\t")
        if len(field) > 8 and field[0] in organelles and field[2] in GENE_TYPES:
            genes[gff3_gene(field[8], True)[0]] = field[0]
    return genes


def drop_plastid(
    blast: Blast,
    rows: list[tuple],
    ref: dict,
    target: dict[str, str],
    outgroups: list[Path],
    located: dict[str, str] | None = None,
) -> list[tuple]:
    """Drop plastid genes by location, or by their best outgroup hit.

    located gives the organelle sequence of each gene. Without it the
    GFF3 is read.
    """
    if located is None:
        located = organelle_genes(ref)
    query = blast.fasta("kept", target, {row[1] for row in rows})
    cyano, alpha = (best_scores(blast, query, db) for db in outgroups)
    kept = []
    for row in rows:
        gene, key, human_bits = row[0], row[1], float(row[9])
        cyano_bits = cyano.get(key, float("-inf"))
        alpha_bits = alpha.get(key, float("-inf"))
        seqid = located.get(gene)
        if seqid == ref["plastid"]:
            continue
        if seqid is None and cyano_bits > max(human_bits, alpha_bits):
            continue
        scores = tuple(
            score(bits) if bits > float("-inf") else ""
            for bits in (cyano_bits, alpha_bits)
        )
        kept.append(row + scores)
    return kept


OUTGROUP_HEADER = ("cyanobacterium_bitscore", "alphaproteobacterium_bitscore")


def proteome_stamp(manifest: dict, bundle: str) -> str:
    """Return a bundle and the checksums of its annotation and proteins."""
    files = manifest["references"][bundle]["files"]
    sums = [files[name].get("sha256", "") for name in ("annotation", "proteins")]
    return "\n".join([bundle, *sums]) + "\n"


def shared_proteome(
    directory: Path, manifest: dict, bundle: str, name: str
) -> tuple[dict[str, str], Path]:
    """Return the proteome of a bundle and its BLAST database from a directory.

    The directory is built when it is missing. It is also built when its
    stamp names another bundle or other files. A new directory is built
    beside it and then renamed. A run that stops halfway leaves the old
    one whole.
    """
    stamp = directory / "stamp.txt"
    want = proteome_stamp(manifest, bundle)
    if not (stamp.exists() and stamp.read_text(encoding="utf-8") == want):
        proteins = proteome(manifest["references"][bundle])
        directory.parent.mkdir(parents=True, exist_ok=True)
        part = Path(tempfile.mkdtemp(prefix=f"{directory.name}.", dir=directory.parent))
        Blast(part).database(name, proteins)
        (part / "stamp.txt").write_text(want, encoding="utf-8")
        shutil.rmtree(directory, ignore_errors=True)
        try:
            part.rename(directory)
        except OSError:
            # Another run built the directory first. Its copy is the same.
            shutil.rmtree(part)
    with open(directory / f"{name}.fa", encoding="utf-8", errors=ERRORS) as handle:
        proteins = {
            header.split()[0]: sequence
            for header, sequence in SimpleFastaParser(handle)
        }
    return proteins, directory / name


def shared_human(directory: Path, manifest: dict) -> tuple[dict[str, str], Path]:
    """Return the human proteome and its BLAST database from a directory."""
    return shared_proteome(directory, manifest, manifest["blast"]["human"], "human")


def reference_directory(human_dir: Path, bundle: str) -> Path:
    """Return the directory that keeps the database of a curated reference.

    It sits in reference-db/ beside the human directory.
    """
    return human_dir.parent / "reference-db" / bundle.replace("/", "_")


def search_reference(ref: dict, category: str, manifest: dict) -> str:
    """Return the bundle whose members a blast bundle searches in a category.

    It is the bundle's blast_reference. A category the reference lacks
    falls back to human.
    """
    chosen = ref.get("blast_reference")
    if chosen and category in manifest["references"][chosen]["categories"]:
        return chosen
    return manifest["blast"]["human"]


def refresh_blast(
    manifest: dict,
    categories: list[str],
    bundles: list[str] | None = None,
    human_dir: Path | None = None,
) -> None:
    """Write the blast snapshots of bundles.

    human_dir keeps the human proteome and database for later runs. The
    databases of the curated references go beside it. See
    shared_proteome and reference_directory.
    """
    references = manifest["references"]
    human_bundle = manifest["blast"]["human"]
    resources = manifest["resources"]
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as scratch:
        blast = Blast(Path(scratch))
        loaded: dict[str, tuple[dict[str, str], Path]] = {}

        def searched(bundle: str) -> tuple[dict[str, str], Path]:
            if bundle not in loaded:
                if human_dir and bundle == human_bundle:
                    loaded[bundle] = shared_human(human_dir, manifest)
                elif human_dir:
                    directory = reference_directory(human_dir, bundle)
                    loaded[bundle] = shared_proteome(
                        directory, manifest, bundle, "reference"
                    )
                else:
                    name = (
                        "human" if bundle == human_bundle else f"reference{len(loaded)}"
                    )
                    proteins = proteome(references[bundle])
                    loaded[bundle] = (proteins, blast.database(name, proteins))
            return loaded[bundle]

        outgroups = []
        for bundle in bundles or references:
            ref = references[bundle]
            if ref["members"] != "blast":
                continue
            target, gene_of, protein_of = keyed(ref)
            target_db = blast.database("target", target)
            for category in ref["categories"]:
                if category not in categories:
                    continue
                chosen = search_reference(ref, category, manifest)
                proteins, database = searched(chosen)
                path = ROOT / "bundles" / chosen / f"{category}.tsv"
                members = {row[0]: row[1] for row in read_tsv(path)}
                rows = reciprocal(
                    blast,
                    members,
                    proteins,
                    database,
                    target,
                    target_db,
                    gene_of,
                    gene_residues(target, gene_of),
                )
                header = BLAST_HEADER if chosen == human_bundle else REFERENCE_HEADER
                # A curated reference tells organelle paralogs apart by
                # itself. Only the human search needs the outgroups.
                if ref.get("plastid") and chosen == human_bundle:
                    if not outgroups:
                        for name in ("cyanobacterium", "alphaproteobacterium"):
                            outgroup = fasta(resources[manifest["blast"][name]])
                            outgroups.append(blast.database(name, outgroup))
                    rows = drop_plastid(blast, rows, ref, target, outgroups)
                    header += OUTGROUP_HEADER
                rows = [(row[0], protein_of[row[1]], *row[2:]) for row in rows]
                out = ROOT / "blast" / bundle / f"{category}.tsv"
                write_tsv(out, header, rows)
                print(out)


def alliance_sources(manifest: dict) -> list[str]:
    """Return the member sources that take their members from Alliance."""
    return [
        name for name, source in manifest["members"].items() if source.get("alliance")
    ]


def refresh(
    manifest: dict,
    source: str,
    bundles: list[str] | None = None,
    human_db: Path | None = None,
) -> None:
    """Write the member snapshots of a source.

    blast searches the given bundles. Without them it searches every
    blast bundle.
    human_db keeps the human proteins and BLAST database to reuse. Any
    other source writes its ground truth for each category it serves.
    """
    groups = {
        name: list(category["hgnc_groups"])
        for name, category in manifest["categories"].items()
        if "hgnc_groups" in category
    }

    if source == "blast":
        refresh_blast(manifest, list(groups), bundles, human_db)
        return
    if source in alliance_sources(manifest) or source == "arabidopsis":
        used = {
            category
            for ref in manifest["references"].values()
            if ref["members"] == source
            for category in ref["categories"]
        }
        groups = {name: ids for name, ids in groups.items() if name in used}
    for category, ids in groups.items():
        out = truth_path(source, category)
        if source == "hgnc":
            rows = [
                truth_row(hgnc, hgnc, "hgnc_group", symbol=symbol, locus_type=locus)
                for hgnc, symbol, locus in hgnc_members(
                    hgnc_group_members(manifest, ids)
                )
            ]
        elif source == "mgi":
            rows = [
                truth_row(mgi, hgnc, "hgnc_mgd_id")
                for mgi, hgnc in mgi_members(hgnc_group_members(manifest, ids))
            ]
        elif source == "arabidopsis":
            members = {row[0] for row in read_tsv(truth_path("hgnc", category))}
            rows = [
                truth_row(agi, hgnc, "published_table", family=family, tables=tables)
                for agi, hgnc, family, tables in arabidopsis_members(manifest, members)
            ]
        else:
            taxids = {
                ref["taxid"]
                for ref in manifest["references"].values()
                if ref["members"] == source
            }
            members = {row[0] for row in read_tsv(truth_path("hgnc", category))}
            orthology = local_path(manifest["resources"]["alliance_orthology"])
            rows = alliance_members(orthology, taxids, members)
            complexes = manifest["members"][source].get("complexes") or {}
            if category in complexes:
                genes = complex_members(manifest, list(complexes[category]))
                leave_out = manifest["members"][source].get("leave_out") or {}
                for gene in leave_out.get(category, []):
                    genes.pop(gene, None)
                rows = with_complexes(rows, genes)
            rows = alliance_truth(rows)
        write_tsv(out, TRUTH_HEADER, rows)
        print(out)
