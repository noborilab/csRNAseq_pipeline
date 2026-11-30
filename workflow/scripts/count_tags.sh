#!/usr/bin/env bash
# Count the 5' ends of each tag directory inside each BED interval, strand by strand.
#
#   bash count_tags.sh [-j <jobs>] <regions.bed> <output table> [<tag directory>...]
#
# Replaces "annotatePeaks.pl <bed> <genome> -strand + -fragLength 1 -raw -d <dirs>": a tag
# whose 1-based 5' position p is on the interval's strand counts towards BED interval
# [s, e) when s < p <= e, which is HOMER's peak start s+1 to end e inclusive. Counts are
# raw and printed to two decimals, as annotatePeaks prints them.
#
# The table keeps the columns the pipeline reads, PeakID, Chr, Start (1-based, as HOMER
# writes it), End and Strand, followed by one "<dir> Tag Count in given bp (<N> Total)"
# column per tag directory, so the R scripts parse it exactly as they parsed HOMER's.
# HOMER's annotation columns, which nothing used, are gone. Rows come out in BED order.
#
# Each <chr>.tags.tsv (or .tags.tsv.gz, when tag directories are stored compressed) is
# sorted by position, so one streaming pass per tag directory
# counts everything while holding only the intervals in memory, and the per-directory
# columns are pasted together at the end. -j counts that many tag directories at once,
# each in its own process with its own copy of the intervals. With no tag directories
# the table has the leading columns only.
set -euo pipefail
jobs=1
if [[ "${1:-}" == "-j" ]]; then
    jobs="$2"
    shift 2
fi
if [[ $# -lt 2 ]]; then
    echo "usage: $0 [-j <jobs>] <regions.bed> <output> [<tagdir>...]" >&2
    exit 1
fi
bed="$1"
out="$2"
shift 2
tmp=$(mktemp -d "${out}.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

# Intervals in BED order, numbered, with header lines dropped. The strand is kept as
# HOMER's tag files write it: 0 for +, 1 for -.
awk -F'\t' -v OFS='\t' '!/^(#|track|browser)/ && NF >= 3 {
    print ++n, $1, ($6 == "-") ? 1 : 0, $2, $3, (NF >= 4 ? $4 : "Peak_" n)
}' "$bed" > "$tmp/regions"

{
    printf 'PeakID\tChr\tStart\tEnd\tStrand'
    for dir in "$@"; do
        dir="${dir%/}"
        total=$(awk -F'\t' '$1 ~ /^genome=/ {print $3; exit}' "$dir/tagInfo.txt")
        printf '\t%s Tag Count in given bp (%s Total)' "$dir" "$total"
    done
    printf '\n'
} > "$tmp/header"
awk -F'\t' -v OFS='\t' '{print $6, $2, $4 + 1, $5, ($3 == 1) ? "-" : "+"}' \
    "$tmp/regions" > "$tmp/col0"

# The counter sees the intervals sorted by chromosome, strand and start, then the tags.
LC_ALL=C sort -t$'\t' -k2,2 -k3,3n -k4,4n -k5,5n "$tmp/regions" > "$tmp/sorted"
count_dir() {
    # A library with no tags at all has no tag files; it then counts zero everywhere.
    # gzip -dcf decompresses .gz files and passes plain ones through unchanged.
    local files=()
    for f in "$1"/*.tags.tsv "$1"/*.tags.tsv.gz; do [[ -e "$f" ]] && files+=("$f"); done
    if [[ ${#files[@]} -eq 0 ]]; then files=(/dev/null); fi
    gzip -dcf "${files[@]}" | awk -F'\t' -v regions="$tmp/sorted" '
        BEGIN {
            # Per chromosome and strand, the intervals in start order: start s, end e and
            # the row they report to.
            while ((getline line < regions) > 0) {
                split(line, f, "\t")
                k = f[2] SUBSEP f[3]
                c = ++cnt[k]
                S[k, c] = f[4] + 0; E[k, c] = f[5] + 0; R[k, c] = f[1]
                if (f[1] > nrow) nrow = f[1]
                lo[k] = 1
            }
            close(regions)
        }
        {
            k = $2 SUBSEP $4
            if (!(k in cnt)) next
            p = $3 + 0
            # Tags arrive in position order, so an interval ending before this tag can
            # never take a later one. Intervals behind a long one stay in the scan, which
            # only costs time, and only when intervals of one strand overlap.
            j = lo[k]; c = cnt[k]
            while (j <= c && E[k, j] < p) j++
            lo[k] = j
            for (; j <= c && S[k, j] < p; j++)
                if (p <= E[k, j]) v[R[k, j]] += $5
        }
        END { for (r = 1; r <= nrow; r++) printf "%.2f\n", v[r] }
    ' > "$2"
}

# Batches of $jobs rather than a rolling pool, because the bash macOS ships (3.2) has no
# "wait -n". A failed count fails the batch's wait and so the script.
i=0
pids=()
for dir in "$@"; do
    i=$((i + 1))
    count_dir "${dir%/}" "$tmp/col$i" &
    pids+=($!)
    if [[ ${#pids[@]} -ge $jobs ]]; then
        for pid in "${pids[@]}"; do wait "$pid"; done
        pids=()
    fi
done
for pid in ${pids[@]+"${pids[@]}"}; do wait "$pid"; done

cols=("$tmp/col0")
for ((j = 1; j <= i; j++)); do cols+=("$tmp/col$j"); done
{ cat "$tmp/header"; paste "${cols[@]}"; } > "$out"
