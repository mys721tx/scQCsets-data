#!/bin/sh
# Print the genes of a gzipped GFF3 whose HGNC IDs are in a list.
# Usage: scripts/hgnc.sh ASSEMBLY_REPORT MEMBERS.tsv ANNOTATION.gff3.gz
#
# MEMBERS.tsv is the output of scripts/hgnc_group.sh. Only genes on the
# primary assembly count. The assembly report names those sequences.
# RefSeq gives the HGNC ID in Dbxref. Ensembl gives it in description.
# The output has the same columns as scripts/mito.sh.
set -eu

gzip -dc "$3" | awk -F '\t' '
BEGIN { OFS = "\t"; print "gene_id", "Name", "biotype" }
FILENAME == ARGV[1] {
    if ($0 !~ /^#/ && $8 == "Primary Assembly") {
        primary[$1] = 1; primary[$5] = 1; primary[$7] = 1
    }
    next
}
FILENAME == ARGV[2] { if (FNR > 1) member[$1] = 1; next }
!($1 in primary) { next }
$3 != "gene" && $3 != "ncRNA_gene" && $3 != "pseudogene" { next }
match($9, /HGNC:[0-9]+/) && (substr($9, RSTART, RLENGTH) in member) {
    id = ""; name = ""; biotype = ""
    n = split($9, attributes, ";")
    for (i = 1; i <= n; i++) {
        key = substr(attributes[i], 1, index(attributes[i], "=") - 1)
        value = substr(attributes[i], length(key) + 2)
        if (key == "gene_id") id = value
        else if (key == "Dbxref" && match(value, /GeneID:[0-9]+/))
            id = substr(value, RSTART + 7, RLENGTH - 7)
        else if (key == "Name") name = value
        else if (key == "biotype" || key == "gene_biotype") biotype = value
    }
    print id, name, biotype
}' "$1" "$2" -
