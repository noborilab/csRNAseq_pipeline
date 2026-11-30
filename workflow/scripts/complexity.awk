# Fragment counts inside the final TSS set for one tag directory, in a single streaming
# pass. Called by qc_complexity.R, which turns them into TSSDistinctFrag, TSSChao1 and
# TSSSaturation.
#
#   gzip -dcf <tag directory>/*.tags.tsv* | awk -f complexity.awk -v regions=<file>
#
# <file> lists the TSS intervals of either strand, since a fragment counts whatever its
# strand: chromosome, BED start and end, sorted by chromosome and start. A tag at 1-based
# position p is inside when start < p <= end for any interval. With the intervals in
# start order, that holds exactly when p is at most the greatest end among those starting
# before p, so overlapping intervals need no merging first. Each tag line is one distinct
# fragment (position, strand and length) with its read count, rounded to an integer as
# R's round() does, half to even. Prints the number of fragments with a positive count,
# how many of those were seen once and twice, and their total count.
BEGIN {
    FS = "\t"
    while ((getline line < regions) > 0) {
        split(line, f, "\t")
        c = ++cnt[f[1]]
        S[f[1], c] = f[2] + 0
        # Greatest end so far on this chromosome.
        M[f[1], c] = (c > 1 && M[f[1], c - 1] > f[3] + 0) ? M[f[1], c - 1] : f[3] + 0
        at[f[1]] = 0
    }
    close(regions)
    F = 0; f1 = 0; f2 = 0; N = 0
}
{
    k = $2
    if (!(k in cnt)) next
    p = $3 + 0
    j = at[k]; c = cnt[k]
    while (j < c && S[k, j + 1] < p) j++
    at[k] = j
    if (j == 0 || p > M[k, j]) next
    x = $5 + 0
    v = int(x)
    d = x - v
    if (d > 0.5 || (d == 0.5 && v % 2 == 1)) v++
    if (v <= 0) next
    F++; N += v
    if (v == 1) f1++
    else if (v == 2) f2++
}
END { printf "%d\t%d\t%d\t%.17g\n", F, f1, f2, N }
