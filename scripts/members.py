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

A member M wins a tie for the best hit with a non-member N when M and N
are in-paralogs by the coverage rule. Human RPSA ties its retrocopy
RPSA2 and wins. Otherwise the protein fails. A protein also fails when
its best hit is a member M and a non-member N scores at least 90% as
high. Its hit on M must also lie within the part of M that N aligns to.
It still passes when M and N are in-paralogs by the coverage rule.

Some members fuse ubiquitin to a ribosomal protein. A ubiquitin-like
protein such as NEDD8 scores almost as high against plain ubiquitin as
against such a member. Its hit lies within the ubiquitin domain of the
member. A true ortholog of the fusion also covers the ribosomal part.

Some genomes annotate a readthrough of two neighboring genes. A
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

from pathlib import Path

from lib.common import load_manifest, parser
from lib.members import alliance_sources, refresh


def main() -> None:
    manifest = load_manifest()
    alliance = alliance_sources(manifest)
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
    refresh(manifest, args.source, args.bundles, args.human_db)


if __name__ == "__main__":
    main()
