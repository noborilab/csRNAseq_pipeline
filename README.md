# csRNA-seq pipeline

Author: Benjamin Jean-Marie Tremblay

This Snakemake pipeline takes paired csRNA-seq (capped small RNA) and input (total RNA)
libraries and uses them to find and quantify transcription start sites (TSSs) across the
genome. In principle it should work for any organism with a genome FASTA.

## Installation

Two environment specs live under `workflow/envs/`:

| File | Purpose |
|------|---------|
| `minimal_env.yaml` | Running the pipeline with bwa and csrnatss, the default TSS caller |
| `full_env.yaml` | The same plus HOMER, every aligner, the test suite and development tools |

```bash
conda env create -f workflow/envs/minimal_env.yaml
conda activate csRNAseq
```

HOMER is only needed for its own TSS callers (see below), so `minimal_env.yaml` leaves it
out. It is on conda for Linux only; elsewhere install it by following
http://homer.ucsd.edu/homer/introduction/install.html. With `--use-conda`, the workflow
uses the tracked `full_env.yaml` (relative to the Snakefile), which covers every supported
aligner and HOMER; on macOS, remove its HOMER entry first. Core analysis versions
are pinned, but exact replay also needs an [environment snapshot](docs/reproducibility.md)
to capture the transitive dependencies.

Four tools of ours are vendored in `workflow/tools`, each at a tagged release recorded in
its `VENDORED` file: [bfqutils](https://github.com/noborilab/bfqutils) (trimming),
[bam2td](https://github.com/noborilab/bam2td) (tag directories),
[csrnatss](https://github.com/noborilab/csrnatss) (TSS calling, when chosen) and
[tssUtils](https://github.com/noborilab/tssUtils) (an R package, for the annotation).
Each can be installed in either of two ways:

- **By the workflow (the default).** The first run compiles bfqutils, bam2td and csrnatss
  against the libraries in the conda environment, which also supplies the compiler, and
  installs tssUtils into its own R library, all in `intermediate_dir/tools`. There is
  nothing to do, and the logs go to `results/logs/build_<tool>.log` and
  `results/logs/install_tssUtils.log`.
- **Manually.** Build the three programs from their repositories as their READMEs
  describe, then point `program / <tool> / executable` at the binaries (a bare `bfqutils`
  works when it is on your PATH). For tssUtils, install it into your R library (for
  instance with `remotes::install_github("noborilab/tssUtils@v0.2.2")`) and set
  `program / tssutils / use_installed: true`. The workflow then builds nothing, which
  suits a cluster whose compute nodes have no compiler. Use the releases recorded in
  `workflow/tools/*/VENDORED`, since those are the versions the pipeline is tested
  against.

TSS calling uses csrnatss by default, a C port of HOMER's `findcsRNATSS.pl` that takes
the genome FASTA (`genome_fasta`) and a GTF (`program / homer / tss / gtf`). It adds two
things HOMER lacks (read filters against small-RNA-like clusters, and an optional
sensitive tier with `sensitive: true`, both described in the configuration guide), and it
needs no HOMER install.

To call TSSs with HOMER itself instead, set `program / homer / tss / program` to
`findcsRNATSS.pl` (or `findcsRNATSR.pl`), install HOMER, and set `program / homer /
genome`. That can be an installed HOMER genome (`perl configureHomer.pl -install tair10`),
which brings its own annotation, or a genome FASTA, with the annotation then supplied
through `program / homer / tss / gtf`.

## Running

Once the environment is set up and your config and sample table are filled in, running the
pipeline is an ordinary Snakemake invocation. `config/config_minimal_example.yaml` holds
the few keys a first run needs, and `config/config.yaml` every key at its default. You will
want at least two cores, since samtools sort runs alongside the aligner, or three with the
HOMER callers, since `findcsRNATSS.pl` always runs three threads.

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
| `genome_fasta` | Genome FASTA, from which the aligner index is built and which csrnatss and the QC plots read | required with csrnatss |
| `program / genome_index` | Aligner index, built from `genome_fasta` when it is absent | required |
| `program / homer / tss / program`, `sensitive` | The TSS caller (the vendored `csrnatss`, or HOMER's `findcsRNATSS.pl` or `findcsRNATSR.pl`) and, with csrnatss, its sensitive tier. The caller's settings sit under `program / homer` whichever caller runs | `csrnatss`, `false` |
| `program / homer / tss / gtf` | Gene annotation (plain or gzipped) for TSS calling. Without it (or, with the HOMER callers, an installed HOMER genome, which brings its own) the caller cannot pick a per-library enrichment threshold and falls back to `default_log2_fold`. Adding one changes your TSS calls, so it is better not to switch mid-project | empty |
| `program / homer / tss / pseudo_count`, `default_log2_fold`, `local_fold` | The caller's thresholds, HOMER's own, which csrnatss shares | HOMER's values |
| `program / homer / genome` | With the HOMER callers: an installed HOMER genome name, or a genome FASTA | empty |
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
| `filtering / tss_region_summit_distance`, `tss_region_max_width` | TSSs on one strand whose summits are within this many bp form one TSS region, cut where wider than the maximum (0 never cuts) | 250, 750 |
| `filtering / tss_region_split_genes`, `tss_region_split_classes` | With annotation, start a new TSS region where the gene or the TSS class changes | `true`, `true` |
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
| `align` | Alignment with bwa-aln, bwa-mem, STAR, bowtie2 or hisat2, then MAPQ and length filtering. The unfiltered alignment is counted on the way past into `qc/align/{sample}.aln.raw.txt`. |
| `make_tagdir` | Tag directory from the BAM, with bam2td. |
| `find_tss_initial` | Per-library TSS calling with csrnatss (or HOMER), using the paired input library as background. Runs on input libraries too, whose calls are used for QC and small-RNA masking. |
| `make_raw_bedgraph`, `raw_bw` | Strand-separated raw 5′-end bedGraphs, streamed from the tag directory by `scripts/tags_to_bedgraph.sh` into `intermediate_dir`, and the raw bigWigs made from them. |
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
| `tss_regions` | Groups the final TSSs into TSS regions (chained on summits, split by gene and class with annotation, and capped in width), summing each region's counts from its TSSs. |
| `install_tssutils`, `tss_shape`, `tss_region_shape`, `annotate_tss_sites`, `annotate_tss` | With `annotation / enable` and a GTF, installs the vendored tssUtils, measures the shape of each final TSS and each TSS region in every library with `csrnatss shape`, annotates the final TSSs with tssUtils (before the regions, which the gene and class splits build from), and then the TSS regions. |
| `results_readme` | The guide to the results folder, `results/README.md`. |
| `run_info` | Provenance: pipeline version and commit, resolved config, reference, index and executable hashes, and installed Python, R and conda package versions. |

## Output

Everything lands in `files / output_dir`, `results/` by default, which also gets a
`README.md` describing what is where for anyone handed the folder. The top level holds the
results most analyses start from:

| File | Contents |
|------|----------|
| `tss.final.bed` | The final TSS set (BED6), one initiation site per TSS. |
| `tss.final.raw.txt`, `tss.final.cpm.txt` | Raw tag counts, and TMMwsp-normalized CPM, per TSS per csRNA library, in `tss.final.bed` order. |
| `tss.final.in.raw.txt` | Raw counts for the same set in the input libraries, used by the final QC. |
| `tss.regions.bed`, `tss.regions.members.txt` | TSS regions, i.e. final TSSs on one strand whose summits lie within `tss_region_summit_distance` (250 bp) of each other, at most `tss_region_max_width` (750 bp) wide and, with annotation, split where the gene or TSS class changes, so that a broad promoter with several initiation sites is one region. The BED score is the number of TSSs, and the members table gives each TSS's region. |
| `tss.regions.raw.txt`, `tss.regions.cpm.txt` | Raw counts and CPM per region, summed from its TSSs. |
| `norm_factors.txt` | edgeR TMMwsp factors and per-million multipliers, based on retained TSS counts. |
| `qc_final_{cs,in}.txt` | Per-library QC on the final set, with each library's `Status`. |
| `run_info.txt` | Provenance for the run. |

and the rest is in folders:

| Folder | Contents |
|--------|----------|
| `bw/` | `{sample}.rpm.{pos,neg}.bw` for each csRNA library, scaled by TMMwsp-adjusted retained-TSS library sizes (`rpm` is a legacy label), and `{sample}.raw.{pos,neg}.bw` for every library, its raw 5′-end counts. Reverse-strand scores are negative. |
| `tss/` | Each library's own calls: the caller's tables (`{sample}.tss.txt`, `.alltss.txt`), its report and chosen threshold (`.stats.txt`), a BED of the calls (`.tss.bed`) and each call's summit (`.tss.summits.txt`). |
| `qc/` | The initial QC tables (`qc_initial_{cs,in}.txt`, the source of the `Status` that decides which libraries leave the consensus), read-flow statistics, replicate correlations, the QC plots (`qc/plots/index.html`, also as `summary.pdf` and `{sample}.pdf`), and per-library detail in `trim/`, `align/` and `libraries/`. See [`docs/qc-metrics.md`](docs/qc-metrics.md). |
| `annotation/` | With `annotation / enable`: each final TSS's class (`pcTSS`, `ncTSS`, `teTSS`), nearest feature, symbol, divergent partner and CPM in every library (`tss.final.anno.txt`); bidirectional non-coding regions and their narrow inner-peak versions (`bidir.*.bed`); thick BEDs (`tss.final.thick_{max,median}[.size1].bed`, and per library `bed_thick/{sample}.tss.thick_{q1_q9,q2_q8,q5}.bed`, the 10 to 90 percentile, 20 to 80 percentile and median spans of TSSs at `annotation / thick_min_cpm` or more); per-library Shannon entropy and Simpson diversity; the full shape table from `csrnatss shape`; and the same for each TSS region (`tss.regions.anno.txt`, with its number of TSSs, their classes, and its strongest TSS and that TSS's class; `tss.regions.thick_*.bed`, `bed_thick/{sample}.regions.thick_*.bed` and `tss.regions.shape.txt`). |
| `tagdir/` | A HOMER-style tag directory per library, from which every count is made. |
| `logs/`, `benchmarks/` | Each step's log, and its run time and memory. |

`files / intermediate_dir` (`results/intermediate` by default) holds what only matters
while a run is going. Trimmed reads, BAMs, raw bedGraphs, per-library size tables and the
built tools can be cleared without making a finished step run again. `consensus/` holds
how the calls became one set: the merged csRNA and input calls and their counts
(`all_cs.*`, `all_in.*`), and the consensus before filtering (`tss.consensus.bed`, equal
to `tss.final.bed` while the filters are at their defaults) with each TSS's summit, its
counts in the csRNA and input libraries and its read-size table; clearing it makes a rerun
rebuild the consensus and everything after it. Results from earlier versions can be moved
into this layout with `workflow/scripts/migrate_results.sh <output_dir>
<intermediate_dir>`, after which a rerun keeps the tag directories rather than starting
again from the reads.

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
the HOMER callers emit rows in the order their threads finish, and the raw bigWigs are
byte-identical between runs.

Four things still differ between two runs, none of them a result: the wall-clock records
in `benchmarks/`, the tool logs in `logs/`, `run_info.txt` (which is meant to be unique per run),
and, with the HOMER callers, one line of `tss/{sample}.stats.txt`, where HOMER records the
random draw it used for its temporary filenames. If you run into a different output directory, further files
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

## AI disclosure

AI coding assistants were used in the making of this pipeline, including its code, tests and
documentation.

## Licence

GNU General Public License v3.0. See [`LICENSE`](LICENSE) for the full text.
