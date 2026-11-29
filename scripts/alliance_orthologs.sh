#!/bin/sh
# Print the orthologs of HGNC members in one species as a TSV.
# Usage: scripts/alliance_orthologs.sh TAXID HGNC.tsv ORTHOLOGY.tsv.gz
#
# HGNC.tsv is the output of scripts/hgnc_group.sh. ORTHOLOGY.tsv.gz is
# the combined orthology file of the Alliance of Genome Resources. Every
# pair in it is kept. The last four columns are the Alliance support
# counts and best-score flags. The ID column is named after the database
# prefix of the species. For zebrafish it is zfin_id.
set -eu

gzip -dc "$3" | awk -F '\t' -v taxon="NCBITaxon:$1" '
BEGIN { OFS = "\t" }
FILENAME == ARGV[1] { if (FNR > 1) member[$1] = 1; next }
/^#/ || $1 == "Gene1ID" { next }
{
    # The file lists each pair in both directions. The flags are read from
    # the human side.
    if ($1 in member && $7 == taxon) {
        human = $1; other = $5; best = $12; rev = $13
    } else if ($5 in member && $3 == taxon) {
        human = $5; other = $1; best = $13; rev = $12
    } else next
    prefix = substr(other, 1, index(other, ":") - 1)
    # MGI IDs keep their prefix. The others drop it.
    id = prefix == "MGI" ? other : substr(other, length(prefix) + 2)
    if (!header++) {
        print tolower(prefix) "_id", "hgnc_id", "AlgorithmsMatch", \
            "OutOfAlgorithms", "IsBestScore", "IsBestRevScore"
    }
    print id, human, $10, $11, best, rev
}' "$2" - | { IFS= read -r header; printf '%s\n' "$header"; sort -u; }
