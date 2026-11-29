#!/bin/sh
# Print the genes on one sequence of a gzipped GFF3 as a TSV.
# Usage: scripts/mito.sh ANNOTATION.gff3.gz SEQID > mito.tsv
#
# The headers are the same for RefSeq and Ensembl. The values are the
# source's own. The gene_id column takes Ensembl's gene_id or RefSeq's
# GeneID. The biotype column takes Ensembl's biotype or RefSeq's
# gene_biotype.
set -eu

gzip -dc "$1" | awk -F '\t' -v seqid="$2" '
BEGIN { OFS = "\t"; print "gene_id", "Name", "biotype" }
$1 == seqid && ($3 == "gene" || $3 == "ncRNA_gene" || $3 == "pseudogene") {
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
}'
