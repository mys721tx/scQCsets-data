#!/bin/sh
# Build the lists of references.yaml into bundles/.
# Usage: scripts/build.sh [BUNDLE...]
#
# Without a bundle every bundle is built. The files come from raw/. The
# members come from the snapshot directory the bundle names: hgnc/, mgi/,
# zfin/, or blast/BUNDLE/. A mito list holds every gene on the sequence
# the bundle names as mito.
set -eu
cd "$(dirname "$0")/.."
. scripts/manifest.sh

[ $# -gt 0 ] || set -- $(bundles)

for bundle in "$@"; do
    ref=".references[\"$bundle\"]"
    annotation="$ref.files[\"annotation\"]"
    report=$(local_path "$ref.files[\"assembly_report\"]")
    members=$(field "$ref.members")
    mito=$(field "$ref.mito")
    mkdir -p "bundles/$bundle"
    for category in $(yq -r "$ref.categories[]" "$manifest"); do
        out="bundles/$bundle/$category.tsv"
        if [ "$category" = mito ]; then
            if [ -z "$mito" ]; then
                echo "$bundle has no mito sequence" >&2
                exit 1
            fi
            read_entry "$annotation" |
                awk -v seqid="$mito" -f scripts/genes.awk > "$out"
        elif [ "$members" = blast ]; then
            read_entry "$annotation" |
                awk -v ids="blast/$bundle/$category.tsv" \
                    -f scripts/genes.awk > "$out"
        else
            read_entry "$annotation" |
                scripts/xref.sh "$report" "$members/$category.tsv" > "$out"
        fi
        echo "$out: $(($(wc -l < "$out") - 1)) genes"
    done
done
