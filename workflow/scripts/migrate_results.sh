#!/usr/bin/env bash
# Move a results directory written by an earlier pipeline version into the current
# layout, so that a rerun with the new version keeps the tag directories instead of
# rebuilding everything from the reads. It handles the layouts of v0.18.0 and earlier
# (bed/, tss_merged/, QC detail loose in qc/) and of v0.19.0 and v0.20.0 (consensus/ in
# the results, region annotation in annotation/regions/).
#
#   bash workflow/scripts/migrate_results.sh <output_dir> <intermediate_dir>
#
# Give the directories that files/output_dir and files/intermediate_dir name in the run's
# configuration, as seen from where the script runs (outside a container, the host paths
# bound to them); they may be the same directory. Only moves and renames are made, nothing
# is deleted, and files already in their new place are left alone, so the script can be
# run again. Moving keeps each file's modification time, which is what Snakemake compares,
# and the moved files have no Snakemake history at their new paths, so it has no reason
# to rebuild them. The rerun then redoes whatever changed since the version that wrote the
# results (from v0.18.0, the read-flow statistics, QC, consensus and everything after it,
# and with csrnatss the calls too; from v0.19.0 or v0.20.0, the consensus and everything
# after it, since the consensus step now writes each TSS's summit). None of that needs
# the reads trimmed or aligned again.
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

# the merged calls and the consensus before filtering into consensus/, which is an
# intermediate now
for f in "$out"/tss_merged/*; do move "$f" "$work/consensus"; done
rmdir "$out/tss_merged" 2> /dev/null || true
for f in "$out"/tss_sizes/*; do move "$f" "$work/tss_sizes"; done
rmdir "$out/tss_sizes" 2> /dev/null || true
move "$out/tss.consensus.bed" "$work/consensus"
move "$out/tss.consensus.sizes.txt" "$work/consensus"
move "$out/tss.consensus.homer.raw.txt" "$work/consensus" tss.consensus.raw.txt
move "$out/tss.consensus.in.homer.raw.txt" "$work/consensus" tss.consensus.in.raw.txt
if [[ "$out" != "$work" ]]; then
    for f in "$out"/consensus/*; do move "$f" "$work/consensus"; done
    rmdir "$out/consensus" 2> /dev/null || true
fi

# region annotation next to the TSS annotation, and both levels' per-library thick BEDs in
# one folder (their names already say which level)
for f in "$out"/annotation/regions/bed_thick/*; do move "$f" "$out/annotation/bed_thick"; done
# the marker Snakemake leaves in a directory() output, which the glob above skips and which
# would keep the folder from being removed (the BEDs are listed outputs now)
rm -f "$out/annotation/regions/bed_thick/.snakemake_timestamp"
rmdir "$out/annotation/regions/bed_thick" 2> /dev/null || true
for f in "$out"/annotation/regions/*; do
    if [[ -f "$f" ]]; then move "$f" "$out/annotation"; fi
done
rmdir "$out/annotation/regions" 2> /dev/null || true

# raw bedGraphs are intermediates now, and so is everything a run with intermediate_dir
# equal to output_dir (the default up to v0.20.0) left in the results
if [[ "$out" != "$work" ]]; then
    for f in "$out"/bedgraph/*; do move "$f" "$work/bedgraph"; done
    rmdir "$out/bedgraph" 2> /dev/null || true
    for d in trim bam tss_sizes tools; do
        if [[ -d "$out/$d" ]]; then move "$out/$d" "$work"; fi
    done
fi

echo "moved $moved files; rerun the pipeline with the new version to finish"
