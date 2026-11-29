#!/bin/sh
# Print the protein-coding members of HGNC gene groups as a TSV.
# Usage: scripts/hgnc_group.sh GROUP_ID... > members.tsv
#
# Members come from the HGNC REST API. A member counts as protein coding
# when its HGNC locus type is "gene with protein product".
set -eu

printf 'hgnc_id\tsymbol\n'
for group in "$@"; do
    curl -sSf -H 'Accept: application/json' \
        "https://rest.genenames.org/fetch/gene_group_id/$group" |
        jq -r '.response.docs[]
            | select(.locus_type == "gene with protein product")
            | [.hgnc_id, .symbol] | @tsv'
done | sort -t : -k 2 -n -u
