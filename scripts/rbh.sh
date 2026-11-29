#!/bin/sh
# Find the genes of another species whose best human hits include a member.
# Usage: scripts/rbh.sh MEMBERS.tsv HUMAN.fa TARGET.fa > hits.tsv
#
# MEMBERS.tsv is a human RefSeq list. One example is ribosomal.tsv. Its
# gene_id and Name columns are read. HUMAN.fa and TARGET.fa come from
# scripts/proteome.sh. The members are searched against the target.
# Each target protein they hit is searched against all human proteins.
# Both searches use blastp with an e-value of at most 1e-5.
#
# A target gene is kept when its best human hit is a member. It is also
# kept when its best member hit M and its best hit T are in-paralogs.
# That holds when M scores higher against T than the target protein
# does. M and T then duplicated after human and the target species split.
# The target gene is co-orthologous to both.
#
# BLAST_BIN names the BLAST+ directory when blastp is not on the PATH.
# THREADS sets the number of threads.
set -eu

bin=${BLAST_BIN:+$BLAST_BIN/}
threads=${THREADS:-4}
work=$(mktemp -d "${TMPDIR:-/tmp}/rbh.XXXXXX")
trap 'rm -rf "$work"' EXIT
export BLAST_USAGE_REPORT=false
tab=$(printf '\t')

pick() {
    awk -v ids="$1" '
    BEGIN { while ((getline id < ids) > 0) want[id] = 1 }
    /^>/ { keep = substr($1, 2) in want }
    keep' "$2"
}

search() {
    "${bin}blastp" -query "$1" -db "$2" -evalue 1e-5 -max_target_seqs 50 \
        -num_threads "$threads" \
        -outfmt "6 qseqid sseqid pident length evalue bitscore"
}

tail -n +2 "$1" | cut -f 1,2 > "$work/members"
cut -f 1 "$work/members" > "$work/member_ids"
pick "$work/member_ids" "$2" > "$work/members.fa"
"${bin}makeblastdb" -in "$3" -dbtype prot -out "$work/target" > /dev/null
"${bin}makeblastdb" -in "$2" -dbtype prot -out "$work/human" > /dev/null

search "$work/members.fa" "$work/target" | cut -f 2 | sort -u \
    > "$work/candidates"
pick "$work/candidates" "$3" > "$work/candidates.fa"
search "$work/candidates.fa" "$work/human" |
    sort -t "$tab" -k 1,1 -k 6,6gr > "$work/reverse"

# Print the best member hit and the best overall hit of each target gene.
awk -F '\t' -v members="$work/members" '
BEGIN {
    OFS = "\t"
    while ((getline line < members) > 0) {
        split(line, field, "\t")
        member[field[1]] = 1
    }
}
$1 != last {
    if (found) print row, best, best_score
    last = $1; best = $2; best_score = $6; found = 0
}
!found && ($2 in member) {
    found = 1
    row = $1 OFS $2 OFS $3 OFS $4 OFS $5 OFS $6
}
END { if (found) print row, best, best_score }' "$work/reverse" > "$work/best"

# Score each best member against the best hit that outranked it.
awk -F '\t' '$2 != $7 { print $2 }' "$work/best" | sort -u > "$work/rivals"
pick "$work/rivals" "$2" > "$work/rivals.fa"
search "$work/rivals.fa" "$work/human" > "$work/paralogs"

printf 'gene_id\thuman_gene_id\thuman_Name\tpident\tlength\tevalue'
printf '\tbitscore\tbest_human_gene_id\tbest_bitscore\tparalog_bitscore\n'
awk -F '\t' -v members="$work/members" -v paralogs="$work/paralogs" '
BEGIN {
    OFS = "\t"
    while ((getline line < members) > 0) {
        split(line, field, "\t")
        name[field[1]] = field[2]
    }
    while ((getline line < paralogs) > 0) {
        split(line, field, "\t")
        pair = field[1] SUBSEP field[2]
        if (!(pair in score) || field[6] + 0 > score[pair])
            score[pair] = field[6] + 0
    }
}
{
    paralog = ""
    if ($2 != $7) {
        if (!(($2, $7) in score) || score[$2, $7] <= $8 + 0) next
        paralog = score[$2, $7]
    }
    print $1, $2, name[$2], $3, $4, $5, $6, $7, $8, paralog
}' "$work/best"
