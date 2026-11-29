#!/bin/sh
# Print the genes of a gzipped GFF3 or GTF whose IDs are in a list.
# Usage: scripts/ids.sh ANNOTATION.gz IDS.tsv > list.tsv
#
# The first column of IDS.tsv holds the gene IDs. Its first line is a
# header. The columns are those of scripts/genes.awk.
set -eu

gzip -dc "$1" | awk -v ids="$2" -f "$(dirname "$0")/genes.awk"
