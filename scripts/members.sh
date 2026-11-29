#!/bin/sh
# Refresh the member snapshots of one source.
# Usage: scripts/members.sh hgnc | mgi | zfin | blast
#
# hgnc writes hgnc/CATEGORY.tsv from the HGNC groups of each category.
# mgi writes mgi/CATEGORY.tsv from the mouse orthologs HGNC records.
# Both query the HGNC REST API. zfin writes zfin/CATEGORY.tsv from the
# Alliance orthology file in raw/. blast writes blast/BUNDLE/CATEGORY.tsv
# for every bundle whose members are blast. It needs the lists of the
# human reference built first. The categories are those of
# references.yaml that have HGNC groups.
set -eu
cd "$(dirname "$0")/.."
. scripts/manifest.sh

categories=$(yq -r '.categories | to_entries[] |
    select(.value.hgnc_groups) | .key' "$manifest")
groups() { yq -r ".categories[\"$1\"].hgnc_groups[]" "$manifest"; }

case $1 in
hgnc | mgi)
    mkdir -p "$1"
    script=scripts/hgnc_group.sh
    [ "$1" = mgi ] && script=scripts/hgnc_mouse.sh
    for category in $categories; do
        "$script" $(groups "$category") > "$1/$category.tsv"
        echo "$1/$category.tsv"
    done ;;
zfin)
    mkdir -p zfin
    orthology=$(local_path '.resources["alliance_orthology"]')
    for category in $categories; do
        scripts/alliance_orthologs.sh 7955 "hgnc/$category.tsv" \
            "$orthology" > "zfin/$category.tsv"
        echo "zfin/$category.tsv"
    done ;;
blast)
    work=$(mktemp -d "${TMPDIR:-/tmp}/members.XXXXXX")
    trap 'rm -rf "$work"' EXIT
    human=$(field '.blast.human')
    proteome() {
        ref=".references[\"$1\"]"
        source=$(field "$ref.annotation.source" | tr '[:upper:]' '[:lower:]')
        proteins=$(local_path "$ref.files[\"proteins\"]")
        annotation=$(local_path "$ref.files[\"annotation\"]")
        scripts/proteome.sh "$source" "$proteins" "$annotation"
    }
    proteome "$human" > "$work/human.fa"
    for bundle in $(yq -r '.references | to_entries[] |
        select(.value.members == "blast") | .key' "$manifest"); do
        proteome "$bundle" > "$work/target.fa"
        mkdir -p "blast/$bundle"
        for category in $(yq -r ".references[\"$bundle\"].categories[]" \
            "$manifest" | grep -v '^mito$'); do
            scripts/rbh.sh "bundles/$human/$category.tsv" "$work/human.fa" \
                "$work/target.fa" > "blast/$bundle/$category.tsv"
            echo "blast/$bundle/$category.tsv"
        done
    done ;;
*) echo "unknown source $1" >&2; exit 2 ;;
esac
