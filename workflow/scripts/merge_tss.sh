#!/usr/bin/env bash
# Strand-aware union of BED intervals, printed as chrom, start, end, strand.
#
#   bash merge_tss.sh <bed>...
#
# Intervals on the same chromosome and strand that overlap or touch (one ending where the
# next starts) are merged into one, which is what "bedtools merge -s" does and what this
# replaces, so that bedtools is not a dependency for this one step. Header, track and
# browser lines are skipped, as bedtools skips them; the per-library BEDs pos2bed.awk writes
# open with a "#tssClusterID" header.
#
# The output is in coordinate order, then end and strand to break ties, so the TSS_<n>
# names the caller assigns by line number follow the genome reproducibly. LC_ALL=C for the
# same reason as in sort_table.sh: chromosome names would otherwise collate by locale.
#
# With no files, or only empty ones, nothing is printed.
set -euo pipefail
if [[ $# -eq 0 ]]; then
    exit 0
fi
awk -F'\t' -v OFS='\t' '!/^(#|track|browser)/ && NF >= 6 {print $1, $2, $3, $6}' "$@" \
| LC_ALL=C sort -t$'\t' -k1,1 -k4,4 -k2,2n -k3,3n \
| awk -F'\t' -v OFS='\t' '
    $1 != chrom || $4 != strand || $2 + 0 > end {
        if (NR > 1) print chrom, start, end, strand
        chrom = $1; strand = $4; start = $2 + 0; end = $3 + 0
        next
    }
    $3 + 0 > end { end = $3 + 0 }
    END { if (NR) print chrom, start, end, strand }' \
| LC_ALL=C sort -t$'\t' -k1,1 -k2,2n -k3,3n -k4,4
