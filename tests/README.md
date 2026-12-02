# Test suite

The tests live in `tests/` and are organized into four layers, from fastest to slowest:

| Layer | Command | Tools needed | Coverage |
|-------|---------|--------------|----------|
| `schema` | `./tests/run_tests.sh schema` | Python + snakemake | samples.schema.yaml, config.schema.yaml |
| `validate` | `./tests/run_tests.sh validate` | snakemake | DAG resolves; all rules present |
| `unit` | `./tests/run_tests.sh unit` | R + edgeR + rtracklayer; samtools + bam2td + HOMER | R scripts and focused regressions, including pre-tag organelle exclusion with preserved QC counts |
| `e2e` | `./tests/run_tests.sh e2e` | all pipeline tools | Full pipeline on synthetic data, in the configurations below |
| `star`, `bowtie2`, `bwa-mem`, `hisat2` | `./tests/run_tests.sh star` (and so on) | the aligner | The default end-to-end case with another aligner |
| `all` | `./tests/run_tests.sh all` | all | Everything, cheapest first |

Run them from the repository root, either inside your Singularity container or with HOMER,
bfqutils, bwa, samtools and R on your PATH.

## Synthetic fixtures

All committed test data lives in `tests/data/`:

| File | Description |
|------|-------------|
| `genome.fa` | 80 kb synthetic chromosome `testchr1` |
| `chrom.sizes` | One-line chrom sizes file |
| `samples.tsv` | 5-sample sheet with a shared input via `input_name` |
| `config.yaml` | Pipeline config pointing at the synthetic fixtures |
| `mirnas.bed`, `trnas.bed` | One placeholder locus each |
| `reads/*.r1.fq.gz` | 500 synthetic reads per sample (~5–10 KB each) |
| `input_control/` | Sample sheets for libraries without a matched input: a mixed sheet (two paired csRNA libraries, one `none`, one `skip_calling`), one with no input libraries at all, a signal-only one, and two that must be refused (a csRNA row missing its input without the flag, and a flagged row that also matches an input) |
| `golden/` | Committed `qc_final_*.txt` from a default e2e run, compared value by value so that a metric changing silently fails the suite (see [Refreshing the golden tables](#refreshing-the-golden-tables)) |
| `unit_fixtures/` | Hand-crafted TSVs for the R-script unit tests |
| `unit_fixtures/aln_summary.sam` | 14 SAM records, one for each branch of `aln_summary.awk` (unmapped, secondary, supplementary, below MAPQ, too short, too many mismatches, no NM tag), with the hand-counted expectations in `unit_assertions.py` |
| `unit_fixtures/tagdir/` | Miniature HOMER tag directories whose read lengths give the read-size composition filter a known right answer, alongside the expected `tss.consensus.sizes.txt` |
| `unit_fixtures/qc_initial_cs.txt` | Minimal QC table for the consensus QC threshold; `condB_csrna1` is FAIL and is the only library seeing `TSS_7`, so excluding failed libraries is observable |
| `unit_fixtures/tss/` | Trimmed per-library `stats.txt` files carrying the enrichment threshold HOMER chose, for the `qc/min_log2_fold` threshold. 1.686 passes a floor of 1, while 0.144 and -0.680 (both real values from Arabidopsis libraries) do not |

### Regenerating fixtures

To regenerate the FASTQs and genome (only needed when changing the synthetic data design):

```bash
python tests/scripts/generate_synthetic_data.py
```

To regenerate the unit-test TSV fixtures:

```bash
python tests/scripts/generate_unit_fixtures.py
```

Then commit the resulting files. (Both scripts are deterministic, with a fixed seed, so
regenerating without changing the design should give you identical output.)

### Refreshing the golden tables

Adding or removing a QC column fails the golden comparison by design. Since `run_tests.sh`
deletes its own output directory on the way out, the refresh needs a run you keep:

```bash
tmp=$(mktemp -d)
cfg=$(python tests/scripts/make_test_config.py "$tmp" "$tmp" "$tmp/index/genome.fa")
snakemake --cores 4 -s workflow/Snakefile --configfile "$cfg"
tests/scripts/update_golden.sh "$tmp"    # prints the diff before overwriting
```

Read the diff before committing it. A changed column set is expected after a deliberate
change, but a changed *value* in a column you did not touch is a regression.

Two columns are pinned for their presence rather than their arithmetic: `snRNA5pPct` and
`tRNA5pPct` read `NA` on every row, because `qc/snrnas` is unset in the test config and no
synthetic read lands within 500 bp of the placeholder tRNA locus in `tests/data/trnas.bed`.
Giving them real values would mean putting signal at those loci, which would also move
`PretRNA`, `PretRNAPct` and `PhosEfficiency`.

## Unit tests

Each file in `tests/unit/*.smk` is a minimal Snakefile with a single rule, whose inputs
point at `tests/data/unit_fixtures/` and whose outputs go to a temporary directory the
runner supplies. The R script under test is left unmodified, so it receives exactly the
same `snakemake@*` object it would in a production run. To run a single unit manually:

```bash
tmp=$(mktemp -d)
snakemake -s tests/unit/normalize.smk \
  --configfile tests/data/config.yaml \
  --config test_outdir=$tmp \
  --cores 1
python tests/e2e/unit_assertions.py normalize $tmp
```

`python tests/scripts/test_trim_adapter.py` runs the production trim rule with real
bfqutils on tiny single-end and paired-end FASTQs. It checks default and custom adapters,
changing the configured adapter on restart, and that paired-end merging accepts no
single-end adapter option. It needs Snakemake, bfqutils and PyYAML, but no aligner, HOMER
or R. `test_tagdir_filter.py`, `test_stats_io.py` and `test_tss_summits.py` (in
`tests/scripts/`) check organelle exclusion while building tag directories, the stats
writer and reader, and the summit of each TSS call from plain and gzipped tags.

### Filtering and provenance regressions

The unit layer also runs `tests/scripts/test_filter_regressions.R` against the production R
scripts. Its cases cover a one-library condition under a two-replicate requirement, QC
exclusion leaving too few replicates, shared input, depth-normalized enrichment, reordered
input rows, mismatched IDs or coordinates, and the disabled filter. The overlap regression
checks the production consensus placement at chromosome boundaries, along dense chains and
across mixed widths and strands; it also compares small cases with an exhaustive
minimum-displacement solution, and runs a full consensus on the boundary case that once
stalled at 100 iterations. The Python provenance tests check content changes, missing
files, index components and the resolution of installed HOMER genomes. None of these need
Snakemake:

```bash
Rscript tests/scripts/test_filter_regressions.R
Rscript tests/scripts/test_overlap_resolution.R
python tests/scripts/test_provenance.py
```

If a manually installed R works interactively but Snakemake cannot load its packages, keep
in mind that Snakemake invokes `Rscript --vanilla`, which skips `.Renviron`. Export the
intended `R_LIBS` before the run and check that R and the packages share an architecture,
and don't mix native R with incompatible conda libraries.

## End-to-end test

The e2e tests run the full pipeline in these configurations:

1. **Default params** (`tss_min_cpm=0`): asserts `tss.final.bed` == `consensus/tss.consensus.bed` row-count.
2. **Strict CPM filter** (`tss_min_cpm=10000, tss_min_samples=3`): asserts `tss.final.bed` has fewer rows.
3. **Annotation enabled**: verifies that HOMER actually reads the GTF (given gzipped, so
   the pipeline must unpack it) and estimates a threshold, and checks the annotation
   outputs, TSS regions and QC plots.
4. **Ratio screen and two-replicate consensus**: verifies that the csRNA and input
   quantification coordinates match, and validates the reference hashes in the manifest.
   Run this case alone with `./tests/run_tests.sh ratio`.
5. **Libraries without a matched input** (`input_control`): the three runnable sheets in
   `tests/data/input_control/` run end to end and are checked by
   `tests/e2e/check_input_control.py`. Unpaired libraries must be called without `-i`
   (HOMER then reports `csRNAinput` as `na`), carry `NA` in every input-derived QC column
   without failing the enrichment check, and still reach the final counts, normalization
   factors and bigWigs. A `skip_calling` library must have no TSS outputs, and a
   signal-only run must stop after the read-flow tables. The two refused sheets, and a
   ratio screen with no paired library, are checked with dry runs. Run this case alone with
   `./tests/run_tests.sh input-control`.
6. **Gzipped tag directories**: the default case with `compress` on must give the same
   tables and byte-identical raw and normalized bigWigs. Run it alone with `./tests/run_tests.sh gzip-tagdir`.
7. **csrnatss as the caller**, with and without its sensitive tier: checks that csrnatss
   made every call, that input libraries are called without
   read filters, and the tiers, annotation, regions and QC plots. Run it alone with
   `./tests/run_tests.sh csrnatss`.

Outputs go to temporary directories and are cleaned up automatically.

## Adding a new test

- **New schema case**: add a TSV to `tests/schema/` and a test method in `test_schemas.py`.
- **New R-script unit test**: copy one of `tests/unit/*.smk`, wire in fixtures, and add assertions to `unit_assertions.py`.
- **New e2e assertion**: add a check in `tests/e2e/assertions.py`.
