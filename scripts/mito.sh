#!/bin/sh
# Print the genes on one sequence of a gzipped GFF3 or GTF as a TSV.
# Usage: scripts/mito.sh ANNOTATION.gz SEQID > mito.tsv
#
# The columns are those of scripts/genes.awk.
set -eu

gzip -dc "$1" | awk -v seqid="$2" -f "$(dirname "$0")/genes.awk"
