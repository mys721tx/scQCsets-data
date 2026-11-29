#!/bin/sh
# Print the genes of a GFF3 whose HGNC, MGI, or ZFIN IDs are in a list.
# Usage: scripts/cat.sh ANNOTATION | scripts/xref.sh REPORT MEMBERS.tsv
#
# The GFF3 comes on standard input. The first column of MEMBERS.tsv holds
# the IDs. Its header is hgnc_id, mgi_id, or zfin_id. Only genes on
# chromosomes and their scaffolds count. Genes on alternate loci and
# patches do not. RefSeq gives the ID in Dbxref. Ensembl gives it in
# description. The output has the same columns as scripts/genes.awk.
set -eu

awk -F '\t' '
BEGIN { OFS = "\t"; print "gene_id", "Name", "biotype" }
FILENAME == ARGV[1] {
    if ($0 !~ /^#/ && $2 !~ /^(alt-scaffold|fix-patch|novel-patch)$/) {
        primary[$1] = 1; primary[$5] = 1; primary[$7] = 1
    }
    next
}
FILENAME == ARGV[2] {
    if (FNR == 1 && $1 == "zfin_id") prefix = "ZDB-GENE-[0-9]+-[0-9]+"
    else if (FNR == 1)
        prefix = toupper(substr($1, 1, index($1, "_") - 1)) ":[0-9]+"
    else member[$1] = 1
    next
}
!($1 in primary) { next }
$3 != "gene" && $3 != "ncRNA_gene" && $3 != "pseudogene" { next }
match($9, prefix) && (substr($9, RSTART, RLENGTH) in member) {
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
