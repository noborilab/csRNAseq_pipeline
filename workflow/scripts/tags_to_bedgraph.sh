#!/usr/bin/env bash
# Write a tag directory as raw 5'-end bedGraphs, one gzipped file per strand.
#
#   bash tags_to_bedgraph.sh <tag directory> <pos.bedGraph.gz> <pos r,g,b> \
#                                            <neg.bedGraph.gz> <neg r,g,b>
#
# Reproduces "makeUCSCfile <dir> -style tss -strand <+|-> -raw -color <c>" byte for byte
# (after decompression) without loading the tag directory into memory. Each
# <chr>.tags.tsv (or .tags.tsv.gz) is sorted by position, so a single streaming pass sums
# the tags at each 5' end and writes both strands at once. As in HOMER, a tag at 1-based position
# p on either strand becomes the interval [p-1, p), every position with tags gets its own
# line (runs are not merged), values are printed to two decimals, and chromosomes come
# out in strcmp order under one track line per file.
#
# gzip -n leaves the name and timestamp out of the gzip header, so two runs on the same
# tag directory write byte-identical files, which makeUCSCfile's own "gzip -f" did not.
set -euo pipefail
if [[ $# -ne 5 ]]; then
    echo "usage: $0 <tagdir> <pos.gz> <pos colour> <neg.gz> <neg colour>" >&2
    exit 1
fi
dir="${1%/}"
name="${dir##*/}"
total=$(awk -F'\t' '$1 ~ /^genome=/ {print $3; exit}' "$dir/tagInfo.txt")
if [[ -z "$total" ]]; then
    echo "no total tag count in $dir/tagInfo.txt" >&2
    exit 1
fi

# Chromosome names come from the tags themselves rather than the file names, which HOMER
# may have sanitised, and are ordered byte-wise as HOMER's strcmp sort orders them.
files=()
while IFS=$'\t' read -r chr f; do
    [[ -n "$chr" ]] && files+=("$f")
done < <(
    for f in "$dir"/*.tags.tsv "$dir"/*.tags.tsv.gz; do
        [[ -s "$f" ]] || continue
        printf '%s\t%s\n' "$({ gzip -dcf "$f" 2> /dev/null || true; } | head -n 1 | cut -f 2)" "$f"
    done | LC_ALL=C sort -t$'\t' -k1,1
)
[[ ${#files[@]} -gt 0 ]] || files=(/dev/null)

# gzip -dcf decompresses .gz tag files and passes plain ones through unchanged.
gzip -dcf "${files[@]}" | awk -F'\t' -v n="$name" -v t="$total" \
    -v out0="gzip -n > '$2'" -v col0="$3" -v out1="gzip -n > '$4'" -v col1="$5" '
    function header(out, s, c,    label) {
        label = sprintf("%s Total Tags = %.2e, normalized to %.2e %s strand", n, t, 0, s)
        printf "track type=bedGraph name=\"%s\" description=\"%s\" color=%s ", label, label, c | out
        printf "visibility=full yLineOnOff=on autoScale=on yLineMark=\"0.0\" " | out
        printf "alwaysZero=on graphType=bar maxHeightPixels=128:75:11 " | out
        printf "windowingFunction=maximum smoothingWindow=off\n" | out
    }
    function flush(d) {
        if (has[d] && val[d] > 0.05)
            printf "%s\t%d\t%d\t%.2f\n", chr[d], pos[d] - 1, pos[d], val[d] | out[d]
        has[d] = 0; val[d] = 0
    }
    BEGIN {
        out[0] = out0; out[1] = out1
        header(out[0], "+", col0); header(out[1], "-", col1)
    }
    $4 == 0 || $4 == 1 {
        d = $4
        # One stream holds every chromosome, so a new chromosome also ends a position.
        if (has[d] && ($3 != pos[d] || $2 != chr[d])) flush(d)
        chr[d] = $2; pos[d] = $3; val[d] += $5; has[d] = 1
    }
    END { flush(0); flush(1); close(out[0]); close(out[1]) }'
