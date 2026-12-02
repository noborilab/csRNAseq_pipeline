#!/usr/bin/env bash
# Move a results directory written by pipeline v0.18.0 or earlier into the layout of
# v0.19.0, so that a rerun with the new version keeps the tag directories instead of
# rebuilding everything from the reads.
#
#   bash workflow/scripts/migrate_results.sh <output_dir> <intermediate_dir>
#
# Give the directories that files/output_dir and files/intermediate_dir name in the run's
# configuration, as seen from where the script runs (outside a container, the host paths
# bound to them); they may be the same directory. Only moves and renames are made, nothing
# is deleted, and files already in their new place are left alone, so the script can be
# run again. Moving keeps each file's modification time, which is what Snakemake compares,
# and the moved files have no Snakemake history at their new paths, so it has no reason
# to rebuild them. The rerun then redoes the read-flow statistics, QC, consensus and
# everything after it, and writes the new raw bigWigs and results/README.md; with
# csrnatss as the caller it also calls the TSSs again, since the caller's version is now
# tracked. None of that needs the reads trimmed or aligned again.
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "usage: bash $0 <output_dir> <intermediate_dir>" >&2
    exit 2
fi
out="${1%/}"
work="${2%/}"
[[ -d "$out" ]] || { echo "no such directory: $out" >&2; exit 1; }
mkdir -p "$work"

moved=0
# move <file> <destination directory> [new name]
move() {
    local src="$1" dest="$2/${3:-$(basename "$1")}"
    [[ -e "$src" ]] || return 0
    if [[ -e "$dest" ]]; then
        echo "kept $src: $dest already exists" >&2
        return 0
    fi
    mkdir -p "$2"
    mv "$src" "$dest"
    moved=$((moved + 1))
}

shopt -s nullglob

# qc/: benchmarks and logs leave, per-library detail goes into subfolders
for f in "$out"/qc/*.benchmark.txt; do move "$f" "$out/benchmarks"; done
for f in "$out"/qc/*.log; do move "$f" "$out/logs"; done
for f in "$out"/qc/*.trimming.txt "$out"/qc/*.trim.*.txt; do move "$f" "$out/qc/trim"; done
for f in "$out"/qc/*.aln.txt "$out"/qc/*.aln.raw.txt "$out"/qc/*.tag_counts.tsv \
         "$out"/qc/*.unmapped.sample.fastq.gz "$out"/qc/*.belowmapq.sample.fastq.gz; do
    move "$f" "$out/qc/align"
done
for f in "$out"/qc/*.five_prime.txt "$out"/qc/*.complexity.txt; do move "$f" "$out/qc/libraries"; done
move "$work/qc/replicate_correlation_initial.txt" "$out/qc"

# bed/ into tss/
for f in "$out"/bed/*; do move "$f" "$out/tss"; done
rmdir "$out/bed" 2> /dev/null || true

# the merged calls and the consensus before filtering into consensus/
for f in "$out"/tss_merged/*; do move "$f" "$out/consensus"; done
rmdir "$out/tss_merged" 2> /dev/null || true
for f in "$out"/tss_sizes/*; do move "$f" "$work/tss_sizes"; done
rmdir "$out/tss_sizes" 2> /dev/null || true
move "$out/tss.consensus.bed" "$out/consensus"
move "$out/tss.consensus.sizes.txt" "$out/consensus"
move "$out/tss.consensus.homer.raw.txt" "$out/consensus" tss.consensus.raw.txt
move "$out/tss.consensus.in.homer.raw.txt" "$out/consensus" tss.consensus.in.raw.txt

# raw bedGraphs are intermediates now
if [[ "$out" != "$work" ]]; then
    for f in "$out"/bedgraph/*; do move "$f" "$work/bedgraph"; done
    rmdir "$out/bedgraph" 2> /dev/null || true
fi

echo "moved $moved files; rerun the pipeline with the v0.19.0 image or checkout to finish"
