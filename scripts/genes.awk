# Print gene_id, Name, and biotype for genes of a GFF3 or GTF stream.
# Set seqid to keep the genes on one sequence. Set ids to a file whose
# first column lists the gene IDs to keep. Its first line is a header.
#
# The gene_id column takes Ensembl's gene_id or RefSeq's GeneID. Without
# either it takes the GFF3 ID with any "source:" prefix removed. The
# biotype column takes Ensembl's biotype or RefSeq's gene_biotype. A GTF
# gene takes its gene_name and gene_biotype from any of its lines. Values
# the source does not give stay empty.
BEGIN {
    FS = OFS = "\t"
    print "gene_id", "Name", "biotype"
    if (ids != "") {
        getline line < ids
        while ((getline line < ids) > 0) {
            split(line, field, "\t")
            wanted[field[1]] = 1
        }
    }
}
function keep(id, sequence) {
    if (seqid != "" && sequence != seqid) return 0
    if (ids != "" && !(id in wanted)) return 0
    return 1
}
$9 ~ /^gene_id "/ {
    match($9, /gene_id "[^"]*"/)
    id = substr($9, RSTART + 9, RLENGTH - 10)
    if (!keep(id, $1)) next
    if (!(id in seen)) { seen[id] = 1; order[++count] = id }
    if (!(id in gtf_name) && match($9, /gene_name "[^"]*"/))
        gtf_name[id] = substr($9, RSTART + 11, RLENGTH - 12)
    if (!(id in gtf_biotype) && match($9, /gene_biotype "[^"]*"/))
        gtf_biotype[id] = substr($9, RSTART + 14, RLENGTH - 15)
    next
}
$3 == "gene" || $3 == "ncRNA_gene" || $3 == "pseudogene" {
    id = ""; raw_id = ""; name = ""; biotype = ""
    n = split($9, attributes, ";")
    for (i = 1; i <= n; i++) {
        key = substr(attributes[i], 1, index(attributes[i], "=") - 1)
        value = substr(attributes[i], length(key) + 2)
        if (key == "gene_id") id = value
        else if (key == "Dbxref" && match(value, /GeneID:[0-9]+/))
            id = substr(value, RSTART + 7, RLENGTH - 7)
        else if (key == "ID") raw_id = value
        else if (key == "Name") name = value
        else if (key == "biotype" || key == "gene_biotype") biotype = value
    }
    if (id == "") { id = raw_id; sub(/^[^:]*:/, "", id) }
    if (keep(id, $1)) print id, name, biotype
}
END {
    for (i = 1; i <= count; i++)
        print order[i], gtf_name[order[i]], gtf_biotype[order[i]]
}
