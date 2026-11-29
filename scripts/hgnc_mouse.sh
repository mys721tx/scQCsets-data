#!/bin/sh
# Print the mouse orthologs of HGNC gene groups as a TSV.
# Usage: scripts/hgnc_mouse.sh GROUP_ID... > members.tsv
#
# Each human member contributes the MGI IDs in its HGNC mgd_id field.
# Pseudogenes are kept. One mouse gene can come from several human genes.
# Each pair gets its own row.
set -eu

printf 'mgi_id\thgnc_id\n'
for group in "$@"; do
    curl -sSf -H 'Accept: application/json' \
        "https://rest.genenames.org/fetch/gene_group_id/$group" |
        jq -r '.response.docs[]
            | .hgnc_id as $hgnc | (.mgd_id // [])[] | [., $hgnc] | @tsv'
done | sort -t : -k 2,2n -k 3,3n | uniq
