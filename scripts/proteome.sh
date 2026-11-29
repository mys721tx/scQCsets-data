#!/bin/sh
# Print the longest protein of each gene as FASTA named by gene ID.
# Usage: scripts/proteome.sh refseq GENOMIC.gff.gz PROTEIN.faa.gz > out.fa
#        scripts/proteome.sh ensembl PEP.fa.gz > out.fa
#        scripts/proteome.sh ghost PROTEIN.zip > out.fa
#
# The gene IDs match those of scripts/genes.awk. RefSeq links a protein
# to its GeneID on the CDS lines of the GFF3. RefSeq readthrough genes
# are left out. Each fuses two genes and would outscore both of them.
# Ensembl names the gene in each header. GHOST names a transcript. Its
# gene is the part before ".v". Stop codons are removed. Most sources
# mark them with "*". GHOST KH marks them with "+".
set -eu

map=$(mktemp "${TMPDIR:-/tmp}/proteome.XXXXXX")
trap 'rm -f "$map"' EXIT

case $1 in
refseq)
    gzip -dc "$2" | awk -F '\t' '
        !match($9, /GeneID:[0-9]+/) { next }
        { gene = substr($9, RSTART + 7, RLENGTH - 7) }
        $3 == "gene" && $9 ~ /description=[^;]* readthrough(;|$)/ {
            readthrough[gene] = 1
        }
        $3 == "CDS" && !(gene in readthrough) &&
        match($9, /protein_id=[^;]+/) {
            print substr($9, RSTART + 11, RLENGTH - 11) "\t" gene
        }' | sort -u > "$map"
    proteins() { gzip -dc "$3"; } ;;
ensembl) proteins() { gzip -dc "$2"; } ;;
ghost) proteins() { unzip -p "$2"; } ;;
*) echo "unknown source $1" >&2; exit 2 ;;
esac

proteins "$@" | awk -v mode="$1" -v map="$map" '
BEGIN {
    while ((getline line < map) > 0) {
        split(line, field, "\t")
        gene_of[field[1]] = field[2]
    }
}
function flush() {
    gsub(/[*+]/, "", seq)
    if (gene != "" && length(seq) > length(best[gene])) best[gene] = seq
}
/^>/ {
    flush()
    header = substr($0, 2)
    split(header, word, " ")
    seq = ""
    if (mode == "refseq") gene = gene_of[word[1]]
    else if (mode == "ensembl") {
        gene = ""
        if (match(header, /gene:[^ ]+/)) {
            gene = substr(header, RSTART + 5, RLENGTH - 5)
            sub(/\.[0-9]+$/, "", gene)
        }
    } else { gene = word[1]; sub(/\.v[0-9].*$/, "", gene) }
    next
}
{ seq = seq $0 }
END {
    flush()
    for (g in best) print ">" g "\n" best[g]
}'
