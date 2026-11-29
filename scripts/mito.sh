#!/bin/sh
# Print the genes on one sequence of a gzipped GFF3 or GTF as a TSV.
# Usage: scripts/mito.sh ANNOTATION.gz SEQID > mito.tsv
#
# The headers are the same for every source. The values are the source's
# own. The gene_id column takes Ensembl's gene_id or RefSeq's GeneID. The
# biotype column takes Ensembl's biotype or RefSeq's gene_biotype. A GTF
# gene takes its gene_name and gene_biotype from any of its lines. Values
# the source does not give stay empty.
set -eu

gzip -dc "$1" | awk -F '\t' -v seqid="$2" '
BEGIN { OFS = "\t"; print "gene_id", "Name", "biotype" }
$1 == seqid && $9 ~ /^gene_id "/ {
    match($9, /gene_id "[^"]*"/)
    id = substr($9, RSTART + 9, RLENGTH - 10)
    if (!(id in seen)) { seen[id] = 1; order[++count] = id }
    if (!(id in gtf_name) && match($9, /gene_name "[^"]*"/))
        gtf_name[id] = substr($9, RSTART + 11, RLENGTH - 12)
    if (!(id in gtf_biotype) && match($9, /gene_biotype "[^"]*"/))
        gtf_biotype[id] = substr($9, RSTART + 14, RLENGTH - 15)
    next
}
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
}
END {
    for (i = 1; i <= count; i++)
        print order[i], gtf_name[order[i]], gtf_biotype[order[i]]
}'
