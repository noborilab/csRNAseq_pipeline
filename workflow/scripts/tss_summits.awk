# Summit of each TSS cluster in one tag directory, in a single streaming pass: the
# 1-based 5' position holding the most reads on the cluster's strand, the lowest such
# position when several tie (the maxPos csrnatss and tssUtils report). Called by
# tss_summits.sh, which prepares the region list and sorts the result.
#
#   gzip -dcf <tag directory>/*.tags.tsv* | awk -f tss_summits.awk -v regions=<file>
#
# <file> lists the clusters, one per line: row number, chromosome, strand (0 for +, 1 for
# -, as HOMER's tag files write it), 1-based start and end, sorted by chromosome, strand
# and start. Clusters may overlap. Each tag file is sorted by position, so on each strand
# a cluster's tags arrive in order: a cluster opens at the first tag at or past its start,
# keeps only its running best position, and closes at the first tag past its end.
#
# One line per cluster with any reads: row, summit, reads at the summit.
BEGIN {
    FS = "\t"; OFS = "\t"
    while ((getline line < regions) > 0) {
        split(line, f, "\t")
        k = f[2] SUBSEP f[3]
        c = ++cnt[k]
        S[k, c] = f[4] + 0; E[k, c] = f[5] + 0; R[k, c] = f[1]
        nx[k] = 0; na[k] = 0
    }
    close(regions)
}
# Closes cluster c of strand key k: its last position competes, then it is printed.
function close_cluster(k, c) {
    if (cv[k, c] > bv[k, c]) { bv[k, c] = cv[k, c]; bp[k, c] = cp[k, c] }
    if (bv[k, c] > 0) print R[k, c], bp[k, c], bv[k, c]
    delete cv[k, c]; delete cp[k, c]; delete bv[k, c]; delete bp[k, c]
}
{
    k = $2 SUBSEP $4
    if (!(k in cnt)) next
    p = $3 + 0
    # Open the clusters starting at or before p.
    while (nx[k] < cnt[k] && S[k, nx[k] + 1] <= p) {
        c = ++nx[k]
        A[k, ++na[k]] = c
        cv[k, c] = 0; cp[k, c] = -1; bv[k, c] = 0; bp[k, c] = -1
    }
    # Close those ending before p, and add the tag to the rest.
    m = 0
    for (i = 1; i <= na[k]; i++) {
        c = A[k, i]
        if (E[k, c] < p) { close_cluster(k, c); continue }
        if (cp[k, c] != p) {
            if (cv[k, c] > bv[k, c]) { bv[k, c] = cv[k, c]; bp[k, c] = cp[k, c] }
            cp[k, c] = p; cv[k, c] = 0
        }
        cv[k, c] += $5
        A[k, ++m] = c
    }
    na[k] = m
}
END {
    for (k in cnt) for (i = 1; i <= na[k]; i++) close_cluster(k, A[k, i])
}
