# SPDX-License-Identifier: GPL-3.0-or-later
"""Refresh the member snapshots of one source.

A snapshot lists the members of one category. Each category of
references.yaml that has HGNC groups gets one snapshot from each source.
The members table of references.yaml lists the sources.

The curated sources are the ground truth. Each writes
ground_truth/SOURCE/CATEGORY.tsv. All of them share one set of columns.
A row pairs a gene of the source in gene_id with a human member in
hgnc_id. The evidence column says where the pair comes from. A source
leaves the other columns it lacks empty.

Each source reads its files from raw/. The resources table of
references.yaml gives the URL and checksums of each one. Fetch them
with download.py --resources first.

Run the steps in this order: hgnc, mgi, the Alliance sources,
arabidopsis, build.py, blast, and build.py again.

sources:
  hgnc   Reads the HGNC REST API answers in raw/. It holds every member
         of the category's HGNC groups. That includes pseudogenes. Each row
         pairs a member with itself. The evidence is hgnc_group. The
         symbol and locus_type columns come from HGNC.
  mgi    Reads the same HGNC answers. Each human member gives the MGI
         IDs in its mgd_id field. The evidence is hgnc_mgd_id. One mouse
         gene can come from several human genes. Each pair gets its own
         row.
  alliance sources
         The members table marks them. Today they are rgd, zfin,
         xenbase, flybase, wormbase, and sgd. Each reads the Alliance
         orthology file in raw/ and ground_truth/hgnc/. It takes the
         species and categories of the references whose members are
         SOURCE.
         Every pair of a human member with a gene of those species is
         kept. The evidence is alliance. The algorithms_match,
         out_of_algorithms, is_best_score, and is_best_rev_score columns
         come from Alliance. The flags are read from the human side. A
         source can name Complex Portal complexes for a category. Their
         members then replace the orthologs. sgd takes the yeast
         mitoribosome that way. Orthology misses the subunits without a
         human ortholog. A member keeps its ortholog rows. A member
         without one gets a row of its own. That row has no hgnc_id. Its
         evidence is complex_portal. The complex column names the
         complex of each member. A member named in leave_out stays out.
  arabidopsis
         Reads published tables. The evidence is published_table. Table S4
         of Lan et al. 2022 lists the cytoplasmic ribosomal proteins of
         Arabidopsis thaliana. Its Table S5 and Supplementary Table 6 of
         Waltz et al. 2019 list the mitochondrial ones. Each gene has a
         family name of Ban et al. 2014. uL1m is one. UniProt gives
         human ribosomal proteins the same names. A UniProt query saved
         in raw/ holds those names. A gene is kept when a
         human protein of its family is in
         ground_truth/hgnc/CATEGORY.tsv. Each pair of the gene and such a
         member gets a row. The family and
         tables columns give its family and the tables that list it.
         Pseudogenes and families without a human member are left out.
  blast  Writes blast/BUNDLE/CATEGORY.tsv for each bundle whose members
         are blast. Bundle IDs after the source limit it to those. It
         reads the lists of the reference in bundles/. Build those first.

The reference is human unless the bundle names a curated bundle as
blast_reference. The references table of blast in references.yaml maps
clades to curated bundles. A category the curated bundle lacks searches
human. A snapshot of a curated reference names its columns reference_
instead of human_.

The blast search runs blastp twice with an e-value of at most 1e-5. The
reference members are searched against every distinct protein of the
bundle. Each protein they hit is searched against all reference
proteins.

A protein passes when its best reference hit is a member. It also passes
when its best member hit M and its best hit T are in-paralogs. That
holds when M scores higher against T than the protein does. Their
alignment must also cover at least 70% of M.

A non-member wins a tie for the best hit. A protein also fails when its
best hit is a member M and a non-member N scores at least 90% as high.
Its hit on M must also lie within the part of M that N aligns to. It
still passes when M and N are in-paralogs by the coverage rule.

Some members fuse ubiquitin to a ribosomal protein. A ubiquitin-like
protein such as NEDD8 scores almost as high against plain ubiquitin as
against such a member. Its hit lies within the ubiquitin domain of the
member. A true ortholog of the fusion also covers the ribosomal part.

Some genomes annotate a readthrough of two neighbouring genes. A
TPD52-MRPS28 readthrough hits MRPS28 with one half and TPD52 with the
other. MRPS28 and TPD52 do not align. The readthrough passes.

A gene is kept when one of its proteins passes. The first search sizes
its e-values by the longest protein of each gene.

Some bundles have a plastid sequence and search human. They drop
plastid proteins. A curated reference needs no such step. Its own
plastid paralogs outscore its members. A gene on the plastid sequence is
dropped. A gene on the mito sequence is kept.

A nuclear gene is searched against a cyanobacterium and an
alphaproteobacterium. Plastids come from cyanobacteria. Mitochondria
come from alphaproteobacteria.

The gene is dropped when its best cyanobacterial hit scores higher than
its best human hit and its best alphaproteobacterial hit. The snapshot
adds both outgroup bitscores.

Each run reads the human proteins and builds their BLAST database. The
reading alone takes about a minute and a half. --human-db DIR keeps the
proteins and the database in DIR. Later runs with the same DIR reuse
them.

DIR is built again when the human reference changes. The curated
references get their own directories in reference-db/ beside DIR.
batch.py passes DIR to every bundle it searches.

environment:
  BLAST_BIN  The BLAST+ directory. Set it when blastp is not on the PATH.
  THREADS    The number of BLAST threads. The default is 4.

examples:
  uv run scripts/members.py hgnc
  BLAST_BIN=/usr/local/ncbi/blast/bin THREADS=8 uv run scripts/members.py blast
  uv run scripts/members.py blast --human-db raw/human-db BUNDLE
"""

import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
import zipfile
from collections.abc import Iterator
from pathlib import Path
from xml.etree import ElementTree

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqRecord import SeqRecord

from lib.build import GENE_TYPES, gff3_gene
from lib.common import (
    ERRORS,
    ROOT,
    TRUTH_HEADER,
    load_manifest,
    local_path,
    parser,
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
) -> list[tuple]:
    """Return the target genes with a protein whose best human hit is a member.

    gene_of gives the gene of each target key. Without it each key is a
    gene. dbsize sizes the database of the first search.
    """
    query = blast.fasta("members", human, members)
    found = blast.search(query, target_db, FORWARD_TARGETS, dbsize)
    candidates = {hit[1] for hit in found}
    query = blast.fasta("candidates", target, candidates)
    # A non-member sorts before a member of the same score.
    reverse = sorted(
        blast.search(query, human_db),
        key=lambda hit: (hit[0], -float(hit[5]), hit[1] in members, "\t".join(hit)),
    )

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
    for row in best:
        rival = outside.get(row[0])
        if row[1] == row[6] and rival:
            if float(rival[5]) >= NEAR_TIE * float(row[5]):
                near[row[0]] = rival[1]
    rivals = {row[1] for row in best if row[1] != row[6] or row[0] in near}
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
) -> list[tuple]:
    """Drop plastid genes by location, or by their best outgroup hit."""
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


def main() -> None:
    manifest = load_manifest()
    alliance = [
        name for name, source in manifest["members"].items() if source.get("alliance")
    ]
    cli = parser(__doc__)
    cli.add_argument(
        "source",
        choices=["hgnc", "mgi", *alliance, "arabidopsis", "blast"],
        metavar="SOURCE",
        help="One of hgnc, mgi, an Alliance source, arabidopsis, or blast. Each "
        "is described below.",
    )
    cli.add_argument(
        "bundles",
        nargs="*",
        metavar="BUNDLE",
        help="With blast, the bundles to search. Without one, every blast "
        "bundle is searched.",
    )
    cli.add_argument(
        "--human-db",
        type=Path,
        metavar="DIR",
        help="With blast, keep the human proteins and BLAST database in DIR "
        "and reuse them.",
    )
    args = cli.parse_args()
    groups = {
        name: list(category["hgnc_groups"])
        for name, category in manifest["categories"].items()
        if "hgnc_groups" in category
    }

    if args.source == "blast":
        refresh_blast(manifest, list(groups), args.bundles, args.human_db)
        return
    if args.source in alliance or args.source == "arabidopsis":
        used = {
            category
            for ref in manifest["references"].values()
            if ref["members"] == args.source
            for category in ref["categories"]
        }
        groups = {name: ids for name, ids in groups.items() if name in used}
    for category, ids in groups.items():
        out = truth_path(args.source, category)
        if args.source == "hgnc":
            rows = [
                truth_row(hgnc, hgnc, "hgnc_group", symbol=symbol, locus_type=locus)
                for hgnc, symbol, locus in hgnc_members(
                    hgnc_group_members(manifest, ids)
                )
            ]
        elif args.source == "mgi":
            rows = [
                truth_row(mgi, hgnc, "hgnc_mgd_id")
                for mgi, hgnc in mgi_members(hgnc_group_members(manifest, ids))
            ]
        elif args.source == "arabidopsis":
            members = {row[0] for row in read_tsv(truth_path("hgnc", category))}
            rows = [
                truth_row(agi, hgnc, "published_table", family=family, tables=tables)
                for agi, hgnc, family, tables in arabidopsis_members(manifest, members)
            ]
        else:
            taxids = {
                ref["taxid"]
                for ref in manifest["references"].values()
                if ref["members"] == args.source
            }
            members = {row[0] for row in read_tsv(truth_path("hgnc", category))}
            orthology = local_path(manifest["resources"]["alliance_orthology"])
            rows = alliance_members(orthology, taxids, members)
            complexes = manifest["members"][args.source].get("complexes") or {}
            if category in complexes:
                genes = complex_members(manifest, list(complexes[category]))
                leave_out = manifest["members"][args.source].get("leave_out") or {}
                for gene in leave_out.get(category, []):
                    genes.pop(gene, None)
                rows = with_complexes(rows, genes)
            rows = alliance_truth(rows)
        write_tsv(out, TRUTH_HEADER, rows)
        print(out)


if __name__ == "__main__":
    main()
