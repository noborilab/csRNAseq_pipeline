# Workflow

The table below lists the rules in `workflow/Snakefile`, roughly in the order they run.
Each library is trimmed, aligned and turned into a tag directory, and TSSs are called in
every library, input libraries included. The calls are merged and quantified for the
initial QC, then built into a consensus set on their summits, quantified again, filtered
and normalized into `tss.final.bed`, and grouped into TSS regions. Rules that a
configuration switches off (an index that already exists, the ratio screen, annotation) do
not run.

| Rule | Step |
|------|------|
| `build_index` | Build the aligner index from `genome_fasta` when none is found at `genome_index`. |
| `trim` | Adapter trimming and length truncation, with bfqutils. |
| `collapse_reads` | With bwa and `program / collapse_reads` (the default), identical trimmed reads collapsed into one record per sequence, named with its number of reads, with bfqutils. |
| `align` | Alignment with bwa-aln, bwa-mem, STAR, bowtie2 or hisat2 (of the collapsed reads with bwa, unless `collapse_reads` is off), then MAPQ and length filtering. The unfiltered alignment is counted on the way past into `qc/align/{sample}.aln.raw.txt`. |
| `make_tagdir` | Tag directory from the BAM, with bam2td, counting each alignment of a collapsed read as the reads it stands for. |
| `find_tss_initial` | Per-library TSS calling with csrnatss (or HOMER), using the paired input library as background. Runs on input libraries too, whose calls are used for QC and small-RNA masking. |
| `make_raw_bedgraph`, `raw_bw` | Strand-separated raw 5′-end bedGraphs, streamed from the tag directory by `workflow/scripts/tags_to_bedgraph.sh` into `intermediate_dir`, and the raw bigWigs made from them. |
| `gather_stats` | Read counts, organellar counts, read-length summary and tag frequencies from the tag directories, plus the alignment loss from the per-library summaries. |
| `merge_initial_tss` | Strand-aware merge of the per-library TSS BEDs, dropping chromosomes absent from `chrom_sizes`. |
| `quantify_initial_{cs,in}_tss` | Quantification of the merged sets in every library, by `workflow/scripts/count_tags.sh`. |
| `qc_initial_tss` | The initial QC table, and the `Status` thresholds that can change the run. |
| `tss_summits` | The summit of each csRNA call (the position with the most reads on its strand), one job per library, by `workflow/scripts/tss_summits.sh`. |
| `collect_consensus_tss` | The consensus set, requiring detection in `tss_min_reps` replicates. Calls are merged on their summits by default, so nearby initiation sites stay separate; narrow TSSs are padded, and those over miRNA or pre-tRNA loci removed. |
| `quantify_final_tss` | Quantification of the consensus set in the csRNA libraries. |
| `tss_size_composition_library`, `tss_size_composition` | Per-cluster read-length composition, one job per library, joined into `tss.consensus.sizes.txt`. Reads nothing while both size filters are off. |
| `normalize_tss_quantification` | CPM, size-composition and optional depth-normalized csRNA/input filters, then edgeR TMMwsp normalization. Writes `tss.final.bed`. Every filter defaults to a no-op. |
| `quantify_consensus_in_tss` | Quantification of the same consensus coordinates in the input libraries, when the ratio screen is enabled. |
| `quantify_final_in_tss` | Quantification of `tss.final.bed` in the input libraries. |
| `qc_five_prime`, `qc_complexity` | Per-library 5′-end precision and library complexity, for the final QC table. |
| `qc_final_tss` | The final QC table, re-derived from `tss.final.bed` rather than copied from the initial one. |
| `generate_normalized_bw` | Raw bedGraphs scaled by the TMMwsp-adjusted library sizes of retained TSSs, with input-called regions optionally masked. |
| `qc_plots_library`, `qc_plots` | QC plots for each called csRNA library, one job per library, then the plots across libraries and the page to browse them all (`qc/plots/index.html`), as PNGs and as PDFs. |
| `tss_regions` | Groups the final TSSs into TSS regions (chained on summits, split by gene and class with annotation, and capped in width), summing each region's counts from its TSSs. |
| `install_tssutils`, `tss_shape`, `tss_region_shape`, `annotate_tss_sites`, `annotate_tss` | With `annotation / enable` and a GTF, installs the vendored tssUtils, measures the shape of each final TSS and each TSS region in every library with `csrnatss shape`, annotates the final TSSs with tssUtils (before the regions, which the gene and class splits build from), and then the TSS regions. |
| `results_readme` | The guide to the results folder, `results/README.md`. |
| `run_info` | Provenance: pipeline version and commit, resolved config, reference, index and executable hashes, and installed Python, R and conda package versions. |
