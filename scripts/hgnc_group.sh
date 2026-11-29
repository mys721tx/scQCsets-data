#!/bin/sh
# Print the members of HGNC gene groups as a TSV.
# Usage: scripts/hgnc_group.sh GROUP_ID... > members.tsv
#
# Members come from the HGNC REST API. Every member is kept. That
# includes pseudogenes. The locus_type column holds the HGNC locus type.
set -eu

printf 'hgnc_id\tsymbol\tlocus_type\n'
for group in "$@"; do
    curl -sSf -H 'Accept: application/json' \
        "https://rest.genenames.org/fetch/gene_group_id/$group" |
        jq -r '.response.docs[] | [.hgnc_id, .symbol, .locus_type] | @tsv'
done | sort -t : -k 2 -n -u
