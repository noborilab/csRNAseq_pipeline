# csRNA-seq pipeline

Author: Benjamin Jean-Marie Tremblay

This Snakemake pipeline takes paired csRNA-seq (capped small RNA) and input (total RNA)
libraries and uses them to find and quantify transcription start sites (TSSs) across the
genome. In principle it should work for any organism with a genome FASTA.

## Installation

Two environment specs live under `workflow/envs/`:

| File | Purpose |
|------|---------|
| `minimal_env.yaml` | Running the pipeline with bwa |
| `full_env.yaml` | The same plus every aligner, the test suite and development tools |

```bash
conda env create -f workflow/envs/minimal_env.yaml
conda activate csRNAseq
```

HOMER is not on conda for every platform, so on anything other than Linux install it by
following http://homer.ucsd.edu/homer/introduction/install.html (and delete the HOMER line
from the yaml first if you still want to use the environment files). With `--use-conda`,
the workflow uses the tracked `full_env.yaml` (relative to the Snakefile), which covers
every supported aligner; on macOS, remove its HOMER entry as well. Core analysis versions
are pinned, but exact replay also needs an [environment snapshot](docs/reproducibility.md)
to capture the transitive dependencies.

[bfqutils](https://github.com/noborilab/bfqutils) and
[bam2td](https://github.com/noborilab/bam2td) can be installed in either of two ways:

- **By the workflow (the default).** Both are vendored in `workflow/tools` at a tagged
  release (recorded in each `VENDORED` file) and compiled on the first run against the
  libraries in the conda environment, which also supplies the compiler. There is nothing
  to do, and the build log goes to `results/qc/build_<tool>.log`.
- **Manually.** Build them from their repositories as their READMEs describe, then point
  `program / bfqutils / executable` and `program / bam2td / executable` at the binaries (a
  bare `bfqutils` works when it is on your PATH). The workflow then builds nothing, which
  suits a cluster whose compute nodes have no compiler. Use the releases recorded in
  `workflow/tools/*/VENDORED`, since those are the versions the pipeline is tested against.

TSS calling can also run without HOMER. With `program / homer / tss / program: csrnatss`
the pipeline builds [csrnatss](https://github.com/noborilab/csrnatss), a C port of
`findcsRNATSS.pl` vendored in `workflow/tools` like the two above, which takes a genome
FASTA and the GTF. It adds two things HOMER lacks (read filters against small-RNA-like
clusters, and an optional sensitive tier with `sensitive: true`, both described in the
configuration guide), and HOMER is then not needed at all.

Installing a HOMER genome with `perl configureHomer.pl -install tair10` is optional, but
convenient when one exists for your organism, since those genomes come with their own
annotation. Otherwise, point `program / homer / genome` at a genome FASTA and supply an
annotation through `program / homer / tss / gtf`.

## Running

Once the environment is set up and your config and sample table are filled in, running the
pipeline is an ordinary Snakemake invocation. You will want at least three cores, since a
couple of the HOMER programs always run three threads internally.

```bash
snakemake --cores 6 --configfile config/config.yaml        # add -n for a dry run first
```

## Testing

The test suite in `tests/` is built around a small synthetic genome and a set of synthetic
FASTQs. It covers schema validation, the correctness of the Snakemake DAG, the R scripts on
their own, and a full end-to-end run.

```bash
./tests/run_tests.sh all         # every layer
./tests/run_tests.sh schema      # schema validation only, and the only layer that
                                 # needs no biology tools installed
```

The other layers can be run individually as `validate`, `unit` and `e2e`. See
[`tests/README.md`](tests/README.md) for the full instructions, including how to
regenerate the fixtures.

## Configuration

`config/config.yaml` is validated against `workflow/schemas/config.schema.yaml`, which
carries a description and a default for every key. The keys below are the ones worth
understanding before a first run, and [`docs/configuration.md`](docs/configuration.md)
covers each of them in full.

| Key | What it does | Default |
|---|---|---|
| `sample_table` | TSV of libraries, keyed on `sample_name` and `sample_type`, with `input_name` to share one input library across conditions | required |
| `chrom_sizes` | Two-column TSV that decides which chromosomes survive the whole pipeline; omit organellar chromosomes here to exclude them | required |
| `program / genome_index` | Aligner index, built from `genome_fasta` when it is absent | required |
| `program / homer / genome` | An installed HOMER genome name, or a path to your own genome FASTA | required |
| `program / homer / tss / gtf` | Gene annotation (plain or gzipped) for TSS calling, needed only when `program / homer / genome` is a plain FASTA, since installed HOMER genomes bring their own. Without an annotation from either source, HOMER cannot pick a per-library enrichment threshold and silently falls back to `default_log2_fold`. Adding one changes your TSS calls, so it is better not to switch mid-project | empty |
| `program / homer / tss / pseudo_count`, `default_log2_fold`, `local_fold` | HOMER's own thresholds, exposed | HOMER's values |
| `program / homer / tss / program`, `sensitive` | The TSS caller (`findcsRNATSS.pl`, `findcsRNATSR.pl` or the vendored `csrnatss`) and, with csrnatss, its sensitive tier | `findcsRNATSS.pl`, `false` |
| `program / keep_unmapped_sample`, `keep_below_mapq_sample` | Retain this many discarded reads per library, so you can check afterwards what they were | 0 |
| `qc / organelle_chroms` | Chromosomes treated as organellar when computing `PctNuclear` | `["Pt", "Mt"]` |
| `qc / min_pct_nuclear`, `min_s_depletion`, `max_pretrna_pct`, `min_cs_frip` | FAIL thresholds behind `Status` in the initial QC table, the table that can change a run (a `min_cs_frip` of 0 is off) | 75, 3, 1, 0 |
| `qc / min_log2_fold`, `min_repl_cor` | WARN only: a learned enrichment threshold, or a replicate group's correlation, below these | 0, 0.8 |
| `qc / min_cs_frip_final`, `min_pct_nuclear_final` | Thresholds for the final QC table, which measures a different region and so needs its own | fall back to the above |
| `qc / plots` | Draw the QC plots and the page to browse them | `true` |
| `filtering / exclude_failed_from_consensus` | Keep a failed library's clusters out of the consensus union | `False` |
| `filtering / tss_min_reps` | Replicates a TSS must appear in to enter the consensus set | 1 |
| `filtering / tss_sensitive_min_reps` | Replicates needed by a consensus TSS that only csrnatss's sensitive calls support | 2 |
| `filtering / tss_merge`, `tss_merge_distance` | Merge the libraries' calls on their summits (calls whose summits lie within the distance form one TSS) or as the union of overlapping windows | `summit`, 25 |
| `filtering / tss_region_gap` | TSSs on one strand within this many bp of each other form one TSS region | 100 |
| `filtering / tss_min_cpm`, `tss_min_samples` | CPM filter applied before TMMwsp normalization | 0, 1 |
| `filtering / tss_cpm_level` | Whether `tss_min_cpm` judges TSS regions (keeping all their TSSs) or single TSSs | `region` |
| `filtering / tss_srna_sizes` | Read lengths to treat as uncapped small RNA, dropping clusters dominated by them | `[]` |
| `filtering / tss_max_top_sizes_fraction` | Drops clusters concentrated in their own commonest read lengths, catching contaminants no size list names | 1, disabled |
| `annotation / enable`, `gff3`, `te_id_pattern`, `te_gene_biotype` | Annotate the final TSSs (needs the GTF), optionally with gene symbols and transposable elements from a GFF3 | `false` |

## Workflow

| Rule | Step |
|------|------|
| `build_index` | Build the aligner index from `genome_fasta` when none is found at `genome_index`. |
| `trim` | Adapter trimming and length truncation, with bfqutils. |
| `align` | Alignment with bwa-aln, bwa-mem, STAR, bowtie2 or hisat2, then MAPQ and length filtering. The unfiltered alignment is counted on the way past into `qc/{sample}.aln.raw.txt`. |
| `make_tagdir` | Tag directory from the BAM, with bam2td. |
| `find_tss_initial` | Per-library TSS calling with HOMER or csrnatss, using the paired input library as background. Runs on input libraries too, whose calls are used for QC and small-RNA masking. |
| `make_raw_bedgraph` | Strand-separated raw 5′-end bedGraphs, streamed from the tag directory by `scripts/tags_to_bedgraph.sh`. |
| `gather_stats` | Read counts, organellar counts, read-length summary and tag frequencies from the tag directories, plus the alignment loss from the per-library summaries. |
| `merge_initial_tss` | Strand-aware merge of the per-library TSS BEDs, dropping chromosomes absent from `chrom_sizes`. |
| `quantify_initial_{cs,in}_tss` | Quantification of the merged sets in every library, by `scripts/count_tags.sh`. |
| `qc_initial_tss` | The initial QC table, and the `Status` thresholds that can change the run. |
| `tss_summits` | The summit of each csRNA call (the position with the most reads on its strand), one job per library, by `scripts/tss_summits.sh`. |
| `collect_consensus_tss` | The consensus set, requiring detection in `tss_min_reps` replicates. Calls are merged on their summits by default, so nearby initiation sites stay separate; narrow TSSs are padded, and those over miRNA or pre-tRNA loci removed. |
| `quantify_final_tss` | Quantification of the consensus set in the csRNA libraries. |
| `tss_size_composition_library`, `tss_size_composition` | Per-cluster read-length composition, one job per library, joined into `tss.consensus.sizes.txt`. Reads nothing while both size filters are off. |
| `normalize_tss_quantification` | CPM, size-composition and optional depth-normalized csRNA/input filters, then edgeR TMMwsp normalization. Writes `tss.final.bed`. Every filter defaults to a no-op. |
| `quantify_consensus_in_tss` | Quantification of the same consensus coordinates in the input libraries, when the ratio screen is enabled. |
| `quantify_final_in_tss` | Quantification of `tss.final.bed` in the input libraries. |
| `qc_five_prime`, `qc_complexity` | Per-library 5′-end precision and library complexity, for the final QC table. |
| `qc_final_tss` | The final QC table, re-derived from `tss.final.bed` rather than copied from the initial one. |
| `generate_normalized_bw` | Raw bedGraphs scaled by the TMMwsp-adjusted library sizes of retained TSSs, with input-called regions optionally masked. |
| `qc_plots` | QC plots across libraries and per csRNA library, as PNGs (browsable through `qc/plots/index.html`) and as PDFs. |
| `tss_regions` | Groups the final TSSs into TSS regions (`filtering / tss_region_gap`), summing each region's counts from its TSSs. |
| `install_tssutils`, `tss_shape`, `tss_region_shape`, `annotate_tss` | With `annotation / enable` and a GTF, installs the vendored tssUtils, measures the shape of each final TSS and each TSS region in every library with `csrnatss shape`, and annotates the final TSSs with tssUtils. |
| `run_info` | Provenance: pipeline version and commit, resolved config, reference, index and executable hashes, and installed Python, R and conda package versions. |

## Output

Everything lands in `files / output_dir`, `results/` by default. The QC tables, and the
supporting files under `qc/`, are described in [`docs/qc-metrics.md`](docs/qc-metrics.md).

| File | Contents |
|------|----------|
| `tss.final.bed` | The filtered consensus TSS set, BED6. Equal to `tss.consensus.bed` while the filters are at their defaults. |
| `tss.final.raw.txt` | Raw tag counts per TSS per csRNA library, in `tss.final.bed` order. |
| `tss.final.cpm.txt` | TMMwsp-normalized CPM counts, in the same order. |
| `tss.final.in.raw.txt` | Raw counts for the same set in the input libraries, used by the final QC. |
| `norm_factors.txt` | edgeR TMMwsp factors and per-million multipliers, based on retained TSS counts. |
| `tss.consensus.bed` | The consensus set before filtering. |
| `tss.regions.bed`, `tss.regions.members.txt` | TSS regions, i.e. final TSSs on one strand within `tss_region_gap` (100 bp) of each other, so that a broad promoter with several initiation sites is one region. The BED score is the number of TSSs, and the members table gives each TSS's region. |
| `tss.regions.raw.txt`, `tss.regions.cpm.txt` | Raw counts and CPM per region, summed from its TSSs. |
| `tss.consensus.sizes.txt` | Per library and cluster, the total reads, the reads at `tss_srna_sizes` lengths, and the share held by the 1 to `tss_top_sizes_max` commonest lengths. Holds cluster names alone while both size filters are off, since nothing then reads the tag directories. |
| `bw/{sample}.rpm.{pos,neg}.bw` | BigWigs scaled by TMMwsp-adjusted retained-TSS library sizes, one per strand. Reverse-strand scores are negative, and `rpm` is a legacy filename label. |
| `qc_final_{cs,in}.txt` | Per-library QC on the filtered set. |
| `qc/qc_initial_{cs,in}.txt` | Per-library QC on the merged initial set, and the source of the `Status` that decides which libraries leave the consensus. |
| `run_info.txt` | Provenance for the run. |
| `qc/plots/index.html` | A page to browse the QC plots: QC metrics against their thresholds, library sizes and TMM factors, read lengths, correlation and PCA, replicate scatters and detection across libraries; and per csRNA library its read lengths against its input, TSS classes, enrichment over input, initiator and nucleotide composition, signal at annotated TSSs and TSS shape. The same plots are in `summary.pdf` and `{sample}.pdf`. |
| `annotation/tss.final.anno.txt` | With `annotation / enable`, each final TSS's class (`pcTSS`, `ncTSS`, `teTSS`), location relative to the nearest feature, the feature and its symbol, divergent partner, and CPM in every library. |
| `annotation/bidir.ncTSS.bed`, `bidir.filt.minimal.bed`, `bidir.filt.minimal_strict.bed` | Bidirectional non-coding TSS regions, and their narrow inner-peak versions (all, and those 100 to 600 bp wide). |
| `annotation/tss.final.thick_{max,median}[.size1].bed`, `annotation/bed_thick/{sample}.tss.thick_{q1_q9,q2_q8,q5}.bed` | Thick BEDs: the cross-library peak (from the library with the highest peak, or the median peak position) and, per library, the 10 to 90 percentile, 20 to 80 percentile and median spans of TSSs at `annotation / thick_min_cpm` or more. |
| `annotation/regions/tss.regions.thick_{max,median}[.size1].bed`, `annotation/regions/bed_thick/{sample}.regions.thick_{q1_q9,q2_q8,q5}.bed`, `annotation/regions/tss.regions.shape.txt` | The same thick BEDs and shape table for TSS regions, marking where initiation concentrates across all of a region's TSSs. |
| `annotation/tss.final.{shannon,simpson}.txt`, `annotation/tss.shape.txt` | Per-library Shannon entropy and Simpson diversity of each TSS, and the full shape and read-feature table from `csrnatss shape`. |

The bigWig multiplier is `1e6 / (TMMwsp factor × sum of retained TSS counts)`, so changing
the retained catalogue can change the track scale even at loci that did not change. The
tracks therefore measure initiation relative to the retained TSSs; they are neither per
million sequenced reads nor an absolute measure of transcription. TMMwsp also makes
assumptions about expression changes, so global shifts need suitable external controls.
See [normalization details](docs/reproducibility.md#normalization-and-bigwig-scale).

## Reproducibility

Given the same software, references, configuration and inputs, the result tables are
ordered deterministically (reproducing the software environment is a separate matter).
Every table is sorted on a coordinate key on the way out of the rule that makes it, because
`findcsRNATSS.pl` emits rows in the order its threads finish, and the bedGraphs are gzipped
without a name or timestamp in the header, so they are byte-identical between runs.

Four things still differ between two runs, none of them a result: the `*.benchmark.txt`
wall-clock records, the tool logs, `run_info.txt` (which is meant to be unique per run),
and one line of `tss/{sample}.stats.txt`, where HOMER records the random draw it used for
its temporary filenames. If you run into a different output directory, further files
differ, but only where a tool records its own command line, absolute paths included.

## Documentation

- [`docs/configuration.md`](docs/configuration.md), the configuration guide, including
  [stricter discovery options](docs/configuration.md#stricter-discovery-options) and the
  optional depth-normalized ratio screen.
- [`docs/reproducibility.md`](docs/reproducibility.md), environment snapshots, reference
  fingerprints and track normalization.
- [`docs/qc-metrics.md`](docs/qc-metrics.md), every QC column, what the numbers do not
  mean, and the supporting files under `qc/`.
- [`docs/why-these-defaults.md`](docs/why-these-defaults.md), the measurements behind the
  defaults and thresholds.
- [`docs/qc-calibration.md`](docs/qc-calibration.md), the protocol tests and libraries
  behind the QC cutoffs and TSS-calling thresholds.
- [`tests/README.md`](tests/README.md), the test suite and its fixtures.
- `CHANGELOG.md`, what changed and why, release by release.

## Licence

GNU General Public License v3.0. See [`LICENSE`](LICENSE) for the full text.

## AI disclosure

AI coding assistants were used in the making of this pipeline, including its code, tests and
documentation.
