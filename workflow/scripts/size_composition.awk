# Read-size composition of each TSS cluster in one tag directory, in a single streaming
# pass. Called by tss_size_composition.R, which writes the table.
#
#   awk -f size_composition.awk -v regions=<file> -v srna="21 22 ..." -v top_max=<n> \
#       <tag directory>/*.tags.tsv
#
# <file> lists the clusters, one per line: row number, chromosome, strand (0 for +, 1 for
# -, as HOMER's tag files write it), BED start and end, sorted by chromosome, strand and
# start. A tag whose 1-based 5' position p is on a cluster's strand belongs to the cluster
# with the greatest start below p, if p <= its end, as findInterval() assigned it before.
# Clusters never overlap within a strand (collect_consensus_tss.R sees to that), and each
# tag file is sorted by position, so a cluster's tags arrive together on their strand:
# only the current cluster's read-length histogram per strand is held, and it is reduced
# to its sums when the next cluster starts.
#
# One line per cluster with any reads: row, reads, reads at the srna sizes, then the reads
# in the cluster's 1..top_max commonest lengths (all of them when it has fewer).
BEGIN {
    FS = "\t"; OFS = "\t"
    while ((getline line < regions) > 0) {
        split(line, f, "\t")
        k = f[2] SUBSEP f[3]
        c = ++cnt[k]
        S[k, c] = f[4] + 0; E[k, c] = f[5] + 0; R[k, c] = f[1]
        at[k] = 0
    }
    close(regions)
    n = split(srna, sz, " ")
    for (i = 1; i <= n; i++) is_srna[sz[i] + 0] = 1
    top_max += 0
}
# Reduce strand key k's current cluster to its sums and print them.
function flush(k,    m, i, j, t, v, lens, vals, total, small, cum) {
    if (!(k in cur)) return
    m = 0; total = 0; small = 0
    for (i = 1; i <= nl[k]; i++) {
        v = hist[k, lens_of[k, i]]
        total += v
        if (lens_of[k, i] in is_srna) small += v
        vals[++m] = v
        delete hist[k, lens_of[k, i]]
        delete lens_of[k, i]
    }
    # Largest first; a cluster holds a few dozen lengths at most.
    for (i = 2; i <= m; i++) {
        t = vals[i]
        for (j = i - 1; j >= 1 && vals[j] < t; j--) vals[j + 1] = vals[j]
        vals[j + 1] = t
    }
    printf "%s\t%.17g\t%.17g", cur[k], total, small
    cum = 0
    for (i = 1; i <= top_max; i++) {
        if (i <= m) cum += vals[i]
        printf "\t%.17g", cum
    }
    printf "\n"
    delete cur[k]
    nl[k] = 0
}
FNR == 1 {
    for (k in cur) flush(k)
    if (NF != 6) {
        printf "unexpected tag file layout in %s: %d columns, expected 6 " \
               "(name, chr, pos, strand, count, len)\n", FILENAME, NF > "/dev/stderr"
        exit 1
    }
}
{
    k = $2 SUBSEP $4
    if (!(k in cnt)) next
    p = $3 + 0
    # The cluster with the greatest start before p, as findInterval() picks it, so a
    # tag lands where the R version put it even if clusters did overlap.
    j = at[k]; c = cnt[k]
    while (j < c && S[k, j + 1] < p) j++
    at[k] = j
    if (j == 0 || p > E[k, j]) next
    r = R[k, j]
    if ((k in cur) && cur[k] != r) flush(k)
    if (!(k in cur)) { cur[k] = r; nl[k] = 0 }
    len = $6 + 0
    if (!((k, len) in hist)) { lens_of[k, ++nl[k]] = len; hist[k, len] = 0 }
    hist[k, len] += $5
}
END { for (k in cur) flush(k) }
