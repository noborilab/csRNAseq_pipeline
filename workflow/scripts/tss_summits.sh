#!/usr/bin/env bash
# Summit of each TSS call in a library's BED, from its tag directory.
#
#   bash tss_summits.sh <tss.bed> <tag directory> [<tss.txt>] > <summits.txt>
#
# Prints one line per BED data line (header, track and browser lines are not counted), in
# BED order: row number, summit (the 1-based position with the most reads on the call's
# strand, the lowest one on a tie), the reads there, and the call's tier: the Tier column
# of the caller's tss.txt (csrnatss -sensitive writes core or sensitive), matched on the
# BED name, and core without one. A call without reads gets its centre and 0. The tag
# files may be plain or gzipped.
set -euo pipefail
bed=$1
tagdir=${2%/}
table=${3:-}
here=$(cd "$(dirname "$0")" && pwd)
shopt -s nullglob
files=("$tagdir"/*.tags.tsv "$tagdir"/*.tags.tsv.gz)
regions=$(mktemp)
found=$(mktemp)
tiers=$(mktemp)
trap 'rm -f "$regions" "$found" "$tiers"' EXIT
if [[ -n "$table" && -s "$table" ]]; then
    awk -F'\t' -v OFS='\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "Tier") c = i; next }
        c { print $1, $c }' "$table" > "$tiers"
fi
awk -F'\t' -v OFS='\t' '!/^(#|track|browser)/ && NF >= 6 {
        print ++n, $1, ($6 == "-" ? 1 : 0), $2 + 1, $3, $4 }' "$bed" \
    | LC_ALL=C sort -t$'\t' -k2,2 -k3,3n -k4,4n > "$regions"
if [[ ${#files[@]} -gt 0 && -s "$regions" ]]; then
    gzip -dcf "${files[@]}" | awk -f "$here/tss_summits.awk" -v regions="$regions" > "$found"
fi
# Every row, in BED order, with the centre for calls that had no reads.
awk -F'\t' -v OFS='\t' -v found="$found" -v tiers="$tiers" '
    BEGIN {
        while ((getline line < found) > 0) { split(line, f, "\t"); s[f[1]] = f[2]; v[f[1]] = f[3] }
        while ((getline line < tiers) > 0) { split(line, f, "\t"); t[f[1]] = f[2] }
    }
    {
        r = $1; tier = ($6 in t) ? t[$6] : "core"
        if (r in s) print r, s[r], v[r], tier; else print r, int(($4 + $5) / 2), 0, tier
    }' "$regions" \
    | LC_ALL=C sort -t$'\t' -k1,1n
