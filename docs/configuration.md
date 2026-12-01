# Configuration

Snakemake validates `config/config.yaml` against `workflow/schemas/config.schema.yaml`,
which carries a description and a default for every key. The entries below are the ones
where that description alone does not really tell you what to set.
[why-these-defaults.md](why-these-defaults.md) explains the reasoning behind the
defaults and the QC thresholds.

## `sample_table`

A TSV with at least three columns, `sample_name`, `sample_type` and `read_r1`. The
optional columns are `replicate`, `read_r2`, `input_name` and `input_control`.

- `sample_name`: base name for the library. Matched csRNA and input libraries share it
  by default, and so do replicates of the same condition. The pipeline groups libraries
  by this name during normalization.
- `sample_type`: `csrna` or `input`.
- `read_r1`: path or paths to R1 FASTQ files, comma-separated for several files
  belonging to one sample.
- `replicate`: integer replicate number, defaulting to 1 when the column is absent.
  Matched csRNA and input libraries must carry the same value.
- `read_r2`: R2 paths for paired-end data, left blank for single-end. A dataset may mix
  the two by leaving the column empty on the single-end rows.
- `input_name`: on csRNA rows only, the `sample_name` of the input library to pair with.
  Use it when several csRNA conditions share one input library; blank means the row
  pairs with its own `sample_name`.
- `input_control`: on csRNA rows only, how the library relates to an input. Blank or
  `matched` (the default) requires exactly one paired input, and a csRNA row without one
  stops the run. The other two values are for libraries that never had an input, such as
  deposited data from other capped small RNA protocols, and have to be set on purpose.
  - `none` calls TSSs without an input. HOMER still finds and thresholds clusters, but
    applies no input-enrichment filter, so the calls keep small-RNA clusters a matched
    input would have removed. The library contributes to the consensus like any other
    (a warning lists such libraries at startup). Its input-derived QC columns
    (`InputCappedPct`, `csEnrichment`, `sDepletion`, `PhosEfficiency`, `miRNADepletion`)
    and `Log2FoldThreshold` read `NA`, the `qc / min_log2_fold` threshold is skipped for it
    rather than failed, and `filtering / tss_min_cs_in_ratio` leaves it out, so
    `tss_min_ratio_samples` counts paired libraries only. A run with no paired library
    at all stops if that ratio filter is on.
  - `skip_calling` maps the library and builds its tag directory, raw bedGraphs and
    read-flow statistics, but calls no TSSs and keeps it out of the consensus. It is
    still quantified on the consensus set and gets counts, CPMs, a normalisation factor
    and bigWigs, without influencing the called libraries in any way: it takes no vote
    in the CPM or size-composition filters, the called libraries' TMMwsp factors are
    fitted without it (its own factor is fitted against the same reference and put on
    the same scale), and it is correlated only with other `skip_calling` libraries of
    its `sample_name`. Every output for the called libraries is therefore identical to
    a run without it. When every csRNA library is `skip_calling` the run is signal-only
    and stops after the tag directories, bedGraphs and `qc/stats_initial_*.txt`.

  A `none` or `skip_calling` row that would also match an input row (by `input_name` or
  `sample_name`, and `replicate`) is rejected, since whether that input was meant to be
  used would be ambiguous. A run made up entirely of unpaired libraries works too: the
  input-side tables are then written empty and the bigWig small-RNA mask has nothing to
  remove.

```
sample_name	sample_type	read_r1	read_r2	input_name	input_control
sample1	csrna	sample1_1.csrna.r1.fq.gz,sample1_2.csrna.r1.fq.gz			
sample1	input	sample1.input.r1.fq.gz	sample1.input.r2.fq.gz		
sample2	csrna	sample2.csrna.r1.fq.gz		sample1	
sample3	csrna	sample3.csrna.r1.fq.gz			none
```

## `chrom_sizes`

Two columns, chromosome name and size in bp, with no header. A samtools fai index works
directly. This file decides which chromosomes survive the whole pipeline: only those
listed reach the merged TSSs, the consensus set and the bigWigs. Omit organellar and
other non-nuclear chromosomes here to exclude them.

## `qc / organelle_chroms`

Chromosomes to exclude before building the tag directories used for TSS calling,
quantification and tracks. Names must match the alignment reference exactly; the
default is `["Pt", "Mt"]`, for Arabidopsis. The retained BAM is unchanged.

Counts for excluded chromosomes are recorded separately in
`qc/{sample}.tag_counts.tsv`, using the same `bam2td` options as the retained tags.
`TotalReads` includes these counts and `OrganelleReads` records the excluded portion,
so `PctNuclear` remains meaningful and `TotalReads - OrganelleReads` equals the
retained tag count. Read-length and strand summaries describe the retained tags.
Changing this list rebuilds tag directories and their downstream outputs.

```yaml
qc:
  organelle_chroms: ["chrM"]          # human / mouse
  organelle_chroms: []                # retain all chromosomes
```

## `program / genome_index`

Path to the aligner's index. When it does not exist and you have set `genome_fasta`, the
pipeline builds it at `genome_index`. Use a directory for STAR and a file prefix for
the other aligners. Keep references immutable within a project; when changing a FASTA,
use a new index path and output directory.

## `program / star` and `program / bowtie2`

STAR defaults to the benchmark's `end_to_end_unique` mode: `align_ends_type:
"EndToEnd"`, `align_intron_max: 1` (no splicing), and
`out_filter_multimap_nmax: 1` (unique mappings only). Bowtie2 defaults to
`extra_params: "--sensitive"`.

## `program / homer / tagdir / compress`

Off by default. When on, `make_tagdir` gzips each `<chr>.tags.tsv` once it has written
the read-length and 5' base summaries, which leaves the tag directories at about a sixth
of their size. Every step that reads tags (quantification, bedGraphs, size composition,
complexity) streams the gzipped files directly. HOMER's TSS calling cannot read them, so
`find_tss_initial` unpacks the two tag directories it needs into its temporary shadow
directory for the length of the job, which costs a few seconds and that much temporary
disk per job. Results are identical either way. Leave it off if you run HOMER commands
by hand on `results/tagdir`, which would then need the files unpacked first
(`gunzip -k results/tagdir/<library>/*.tags.tsv.gz`).

## `program / homer / genome`

A HOMER genome name such as `hg38`, `mm10` or `tair10`, matching a genome configured in
your HOMER installation, or else a path to a FASTA of your own genome.

## `program / homer / tss / gtf`

Gene annotation passed to HOMER as `-gtf`. It is empty by default, and you only need to
set it when `program / homer / genome` points at a plain genome FASTA, because an
installed HOMER genome already carries an annotation of its own.

If HOMER has no annotation from either source, it has no annotated-TSS and exon sets to
use as true and false positives, so it cannot choose an enrichment threshold from the
data and falls back to `default_log2_fold` instead. It does so quietly: the log reports
empty TP and FP sets, and `tss/<sample>.stats.txt` reports the promoter-distal and
stable-transcript fractions as placeholders, which the pipeline rewrites to `na`. With a
GTF the same library reports non-empty sets and a threshold taken from its own data.

Supplying an annotation **changes your TSS calls**, so it is worth comparing a run that
has one against your existing consensus instead of switching over mid-project.

```yaml
program:
  homer:
    tss:
      gtf: "/path/to/annotation.gtf"
```

While judging whether the GTF took effect, ignore the `Skipping TSS assignment (can't
find file for genome ...)` line. It comes from the `annotatePeaks` calls inside HOMER
wanting a full HOMER genome directory for their own TSS-distance annotation, and it
appears either way. The TP and FP counts are the signal.

## `program / homer / tss / program`, `pseudo_count`, `default_log2_fold`, `local_fold`

`findcsRNATSS.pl` calls itself a legacy placeholder and points at `findcsRNATSR.pl`. The
two are the same program, and their output tables are identical row for row, so
switching changes only file names and labels, which the pipeline normalises. The default
stays on the legacy name because `findcsRNATSR.pl` ships with an unpatched `use lib`
pointing at its author's own install, so it finds `HomerConfig` only when HOMER's `bin`
is on `PERL5LIB`. Check that inside your container before setting `program:
"findcsRNATSR.pl"`.

Three HOMER thresholds are configurable, each defaulting to HOMER's own value:

- `pseudo_count` (1.0). HOMER adds this to both sides of the enrichment ratio, which is
  stabilizes ratios at low coverage. Increasing it reduces ratios driven by small
  counts, but neither its default nor a larger value requires nonzero input coverage
  or guarantees that a cluster passes the other calling criteria.
- `default_log2_fold` (1) is the threshold HOMER uses whenever it has no annotation.
- `local_fold` (2) is the local enrichment required during initial TSS identification.

### `program: csrnatss` and `sensitive`

`csrnatss` runs the copy of [csrnatss](https://github.com/noborilab/csrnatss) vendored in
`workflow/tools` (built on the first run; `program / csrnatss / executable` points at an
existing binary instead). It is a C port of `findcsRNATSS.pl` that reproduces HOMER's
calls exactly in its compatibility mode; the pipeline runs its default mode, which fixes
HOMER's bugs and differs from it in three ways that change the calls. Clusters may be
50 bp apart rather than 200, which separates the initiation sites of broad promoters.
Clusters whose median read length is 24 nt or less (small RNAs) are dropped, and so are
spikes, piles of 10 or more reads at one position without a pyrimidine-purine
initiator. It takes a FASTA genome, `program / homer / genome` when that is a file and
`genome_fasta` otherwise, reads gzipped tag directories without unpacking them, and uses
the same size, threshold and GTF settings as HOMER. `extra_args` reaches it too, so
`-minDist`, `-coreMinMedianLength` and the other options in its NOTES.md can be changed
there.

`sensitive: true` adds csrnatss's sensitive tier: clusters found again without the local
background filter (`-L 0`), kept when most of their reads start on a pyrimidine-purine
initiator, and reported next to the core clusters with a `Tier` column. On six
Arabidopsis shoot libraries it found about a fifth more reproducible TSS loci and some
8,000 new loci per library, two thirds of which reproduced in the other replicate. Those
reproduce less often than core calls, so with `filtering / tss_merge: summit` a consensus
TSS supported only by sensitive calls needs `filtering / tss_sensitive_min_reps` (2)
libraries of one sample.

## `filtering / exclude_failed_from_consensus`

The consensus set is a union, so a library that fails QC does not merely have poor
numbers of its own: its calls enter the shared set and everything downstream
quantifies them, including any false calls. Failing a QC threshold does not itself label
individual loci as false. Set this to drop failed libraries from the union. It
defaults to `False`, and the pipeline prints a warning that names the offending
libraries either way.

```yaml
filtering:
  exclude_failed_from_consensus: true
```

Only `FAIL` excludes a library (see [QC status](#qc-status));
`WARN` does not. Consider `tss_min_reps: 2` alongside it, so no single library can inject
a TSS on its own.

## `filtering / tss_merge` and `filtering / tss_merge_distance`

How the libraries' calls become one consensus set. With `summit` (the default), each
call is placed at its summit, the position with the most reads on its strand (the lowest
one on a tie), which rule `tss_summits` reads from the library's tag directory. Calls whose
summits lie within `tss_merge_distance` bp of their neighbours on a strand form one group,
and a group is a TSS when some sample has calls in it from `tss_min_reps` of its
libraries. The TSS's region spans its calls' windows, padded to 150 bp around their centre
and cut halfway to the summit of the next TSS on the strand, so a TSS can be narrower than
150 bp where it touches a neighbour. With `union`, every chain of overlapping call windows
becomes one region instead, which joins neighbouring initiation sites whenever their
windows overlap, and the regions are then padded to 150 bp and shifted apart.

The default of 25 bp comes from replicate summits of the same TSS, which fall on the same
base three times in four and within 25 bp nine times in ten (six Arabidopsis shoot
libraries). On those libraries, with HOMER's calls and `tss_min_reps: 1`, merging on
summits gave 67,446 consensus TSSs against 57,290 for the union, 44.0% at annotated TSSs
against 43.3%, 4.3% in exon interiors against 4.6%, and 15 regions holding two annotated
TSSs more than 50 bp apart against 91; with `tss_min_reps: 2` the counts were 45,347 and
45,036 and the other proxies moved the same way. Calls spaced more closely than HOMER's
200 bp gain more from it. Switching between the two changes an existing project's
consensus set and everything quantified from it.

## `filtering / tss_cpm_level`

What `tss_min_cpm` and `tss_min_samples` judge. With `region` (the default) the consensus
TSSs are grouped as `tss_regions` groups the final ones, their counts summed, and every
TSS of a region that passes is kept, so the weaker initiation sites of a well-expressed
promoter are not filtered away one by one. `site` judges each TSS alone, as before.

## `qc / plots`

On by default. `qc_plots` writes `qc/plots/index.html`, a page to browse every plot, with
the same plots as PNGs and in `summary.pdf` and one PDF per called csRNA library. Plots
whose data a run lacks say so: TSS classes, enrichment and the metaplot need the GTF, the
initiator plot needs a genome FASTA and summit merging, and TSS shape needs csrnatss as
the caller. It takes about a minute for six Arabidopsis libraries.

## `filtering / tss_region_gap`

With summit merging, each final TSS is one initiation site, so a broad promoter is several
TSSs. `tss_regions` groups TSSs on the same strand that lie within `tss_region_gap`
(100 bp) of each other, or touch, into TSS regions, and sums their raw counts and CPMs
(already TMMwsp-normalized, so they add). Use the TSSs for initiation-site questions such
as shape and position, and the regions for promoter-level counts. On six Arabidopsis
shoot libraries, the summit-level consensus of csrnatss's default mode (81,425 TSSs)
formed 53,920 regions at 100 bp, close to the 53,283 regions the previous HOMER-based
consensus forms by the same rule, and with `sensitive: true` 92,149 TSSs formed 61,278
regions. The annotation table, when enabled, gives each TSS's region.

## `annotation`

Off by default. With `enable: true` and a GTF (`program / homer / tss / gtf`), three rules
annotate the final TSSs into `<output_dir>/annotation`. `install_tssutils` installs the
copy of [tssUtils](https://github.com/noborilab/tssUtils) vendored in `workflow/tools`
into the intermediate directory; it needs GenomicFeatures and txdbmaker, which the
environment files list. `tss_shape` runs `csrnatss shape` (built like the other
vendored tools) on the final TSSs in every csRNA library, scoring each library as its
normalized bigWig holds it, which gives the thick BEDs and the entropy and diversity
tables. `annotate_tss` classes each TSS with tssUtils' `annotateTSS` against the GTF's
transcripts and 5′ UTRs, and finds the bidirectional non-coding regions and their
narrow inner-peak versions.

`gff3` adds gene symbols from the `Name` attribute; with `te_id_pattern` (a regular
expression for transposable element copy IDs, `^AT[1-5CM]TE[0-9]+$` for TAIR) TSSs at
TE copies become `teTSS`, and `te_gene_biotype` (`other` in TAIR12) does the same for TE
genes. `promoter_distance` (200 bp) and `divergent_distance` (500 bp) set the promoter
window and the pairing of opposite-strand TSSs, `bidir_strict_width` the widths kept in
`bidir.filt.minimal_strict.bed`, and `thick_min_cpm` the CPM a TSS needs in a library for
that library's thick BEDs. `tss_region_shape` writes the same thick BEDs and shape table
for the TSS regions in `annotation/regions`, where the thick part marks where initiation
concentrates across all of a region's TSSs. With these settings on the six Arabidopsis shoot libraries the
annotation table, the bidirectional BEDs and the thick BEDs were identical to those the
project's own annotation script wrote, and the entropy and diversity values agreed to
within 1e-14. Enhancers, TSS-enhancer correlations and spreadsheet copies are left to
downstream analysis.

## QC status

Set by `qc / min_pct_nuclear`, `min_s_depletion`, `max_pretrna_pct`, `min_cs_frip`,
`min_log2_fold` and `min_repl_cor`.

Each csRNA library is `Ok`, `WARN` or `FAIL`. FAIL marks a technical failure, and only
FAIL acts on anything (`filtering / exclude_failed_from_consensus`). Its thresholds are those
that separated collapsed libraries from sound ones in two Arabidopsis projects, each with
a wide margin:

| threshold | FAIL when | sound | collapsed |
|---|---|---|---|
| `min_pct_nuclear` | nuclear share below 75 | 79 to 98 | 40 to 69 |
| `min_s_depletion` | small-RNA depletion against the matched input below 3 | 5.3 to 35 | 0.97 to 1.5 |
| `max_pretrna_pct` | pre-tRNA reads (with `qc / trnas`) above 1 | 0.12 to 0.79 | 1.4 to 5.9 |
| `min_cs_frip` | csFRiP below this; 0, the default, turns it off | | |

A threshold that applies but cannot be evaluated fails; one whose data the run lacks (no
matched input, no tRNA annotation) does not apply. csFRiP and the learned enrichment
threshold overlapped between sound and collapsed libraries, and the threshold depends on
the input library and the biology (sound libraries learned anything from -0.25 to 1.9),
so neither fails a library by default.

WARN names its reasons in the `Warnings` column: a learned threshold below
`min_log2_fold` (0, so calls below their input are accepted), a replicate group whose
lowest Spearman correlation is below `min_repl_cor` (0.8), a csFRiP more than 0.15 below
the project's median, fewer than half of the TSSs detected, and `NoCapCheck` when neither
small-RNA depletion nor pre-tRNA reads could be checked, which leaves nuclear share as the
only FAIL check (set `qc / trnas`, or `min_cs_frip`, for libraries without a matched input).

These are calibrated on Arabidopsis and on two kinds of failure, loss of the capped
signal and uncapped RNA, as [Where the QC cutoffs and TSS-calling thresholds come from](qc-calibration.md)
describes; check them against known good and bad libraries of your own.
The thresholds reach the QC rules as params, so changing one reruns the QC tables.

## `program / keep_unmapped_sample` and `program / keep_below_mapq_sample`

How many discarded reads to keep per library, from each of the two classes that account
for most of the alignment loss. Both default to 0, which writes nothing.

| Key | File | What it holds |
|---|---|---|
| `keep_unmapped_sample` | `qc/{sample}.unmapped.sample.fastq.gz` | reads that never aligned |
| `keep_below_mapq_sample` | `qc/{sample}.belowmapq.sample.fastq.gz` | reads that aligned but fell below `filtering / alignment_mapq` |

A large share of a csRNA-seq library can be lost at alignment, and with `keep_bam`,
`keep_trimmed_fastq` and `bwa_aln / keep_sai` all false neither the aligned nor the
unaligned reads survive the run, so a contaminant screen afterwards means aligning
again. A few hundred thousand reads of each costs a few MB.

```yaml
program:
  keep_unmapped_sample: 200000
  keep_below_mapq_sample: 200000
```

They are separate keys and separate files because the two classes mean opposite things.
A read that never aligned came from something that is not in your genome, or is too
short or too poor to place. A read below the MAPQ floor placed fine and placed somewhere
else equally well, which with bwa means MAPQ 0 and a multi-mapper. `BelowMapqReads` is
usually the larger class and the one to look at first when asking where a big loss went.

There are two further points about these files. Reads in the below-MAPQ sample are
written as sequenced, so a reverse-strand alignment is reverse-complemented back out of
alignment orientation first. And each sample is the **first** N reads of its class in
the order the aligner emitted them, which is roughly flowcell order rather than a random
draw, so it will tell you what these reads are but is no basis for quantifying anything.
A library with no reads in a class gets no file, and `qc/{sample}.aln.raw.txt` records
the zero.

With STAR the below-MAPQ sample comes from the alignment stream as with every other
aligner, while the unmapped sample needs `--outReadsUnmapped Fastx`, which the pipeline
adds.

## `qc / min_cs_frip_final` and `qc / min_pct_nuclear_final`

The initial and final QC tables both report `csFRiP`, measured against the initial
merged TSS set in one and against `tss.final.bed` in the other, so one number cannot
apply to both. Every library's `csFRiP` falls when the consensus set shrinks, purely from
the set getting smaller, so a threshold tuned on the initial table flags sound libraries in
the final one.

Both keys are unset by default and fall back to `min_cs_frip` and `min_pct_nuclear`.

```yaml
qc:
  min_cs_frip: 0.80         # applies to the initial table, and the consensus through it
  min_cs_frip_final: 0.70   # applies to the final table only
```

Only the initial `Status` feeds `collect_consensus_tss`. See the closing note in
[qc-metrics.md](qc-metrics.md).

## `filtering / tss_min_cpm` and `filtering / tss_min_samples`

The pipeline applies this filter after quantification and before TMM normalization. A
TSS reaches `tss.final.bed` only if its CPM, counts per million library-size reads
without TMM, is at least `tss_min_cpm` in at least `tss_min_samples` csRNA samples. The
defaults of 0 and 1 keep every TSS. Here the library size is the sum of counts
in all consensus TSSs before filtering, not all sequenced or mapped reads.

```yaml
filtering:
  tss_min_cpm: 1
  tss_min_samples: 2
```

## `filtering / tss_srna_sizes` and the read-size composition filter

Abundant processed small RNAs can survive library preparation and be called as TSSs.
Concentration at 21–25 nt can flag plant small-RNA contamination, but read length alone
does not establish RNA origin or cap chemistry. Size selection, trimming, sequencing
length and sampling depth also shape this distribution. Validate the filter against
known initiation loci and examine the clusters it removes.

List the contaminating lengths in `tss_srna_sizes`. The pipeline then drops a TSS when
more than `tss_max_srna_fraction` of its reads fall in those sizes. Only libraries with
at least `tss_srna_min_reads` reads in the TSS get a vote, and `tss_srna_min_samples` of
them must agree before the TSS goes. The default `[]` disables the filter, and while the
filter is off, `tss_size_composition` does not read the tag directories at all.

```yaml
filtering:
  tss_srna_sizes: [21, 22, 23, 24, 25]
  tss_max_srna_fraction: 0.5
  tss_srna_min_reads: 100
  tss_srna_min_samples: 1
```

`tss_srna_min_samples: 1` drops a TSS that any single library flags, which is the
sensitive choice when libraries differ in size selection: a 40-80 nt library cannot see
a 24 nt population that a 20-80 nt library shows plainly, so demanding agreement would
let the contaminant through. Raise it to keep a TSS that only one library objects to.

The per-TSS counts land in `tss.consensus.sizes.txt` whether or not the filter removes
anything.

## `filtering / tss_max_top_sizes_fraction` and the top-lengths filter

The size list above catches only contaminants whose length you can name in advance. This
filter needs no list and asks how concentrated a cluster is in its commonest read
lengths. Processed RNAs can be concentrated in one or two lengths, whereas many
promoter-derived libraries have broader distributions. This is a heuristic: a narrow
insert distribution is not proof of contamination, and a focused 5′ initiation site
can still produce heterogeneous RNA lengths. Technical size selection and truncation
must be considered before applying the filter.

Set `tss_max_top_sizes_fraction` below 1 to enable it and `tss_top_sizes_n` for how many
lengths to add up. The `tss_srna_min_reads` and `tss_srna_min_samples` thresholds apply here
too.

```yaml
filtering:
  tss_top_sizes_n: 2
  tss_max_top_sizes_fraction: 0.8
```

At a weakly expressed TSS the pipeline estimates concentration from very few reads, so
the flag rate depends on depth. That is why `tss_srna_min_reads` defaults to 100. Real
single-locus contaminants are usually very abundant, so the floor keeps them while
dropping most of the small-sample noise. Lower it to around 30 to be more sensitive.

`tss_size_composition` precomputes the share held by the 1 to `tss_top_sizes_max`
commonest lengths, 5 by default, and `normalize_tss_quantification` picks out the one
`tss_top_sizes_n` asks for, so retuning `tss_top_sizes_n` within that bound costs
nothing and it must not exceed it. Only `tss_srna_sizes` and `tss_top_sizes_max` force a
re-read of the tag directories.

## Stricter discovery options

The defaults retain a permissive discovery catalogue. For a study with at least two
biological replicates per condition, the following is a starting point to evaluate,
not a universally validated preset. Merge these keys into your existing configuration:

```yaml
filtering:
  exclude_failed_from_consensus: true
  tss_min_reps: 2
  tss_min_cpm: 1
  tss_min_samples: 2
  # Optional plant-specific screens; inspect losses at known promoters first.
  tss_srna_sizes: [21, 22, 23, 24, 25]
  tss_max_srna_fraction: 0.5
  tss_top_sizes_n: 2
  tss_max_top_sizes_fraction: 0.8
  tss_srna_min_reads: 100
  tss_srna_min_samples: 1
qc:
  min_pct_nuclear: 75
  min_s_depletion: 3
  max_pretrna_pct: 1
```

Calibrate the QC thresholds against known good and bad libraries before using them to exclude
libraries; the defaults come from two Arabidopsis projects (see [QC status](#qc-status)).
`tss_min_reps` requires support within a condition, after QC exclusion. A condition
with fewer surviving libraries contributes no new loci, though its libraries are still
quantified at loci contributed by other conditions. QC exclusion affects discovery
only: failed libraries remain in count matrices, normalization and size-filter voting.
For a final biological analysis, remove rejected libraries from the sample table and
rerun in a new output directory; otherwise they can still influence those steps.

The CPM sample count applies across all csRNA libraries. The size filters can delete a
cluster globally because of one library (`tss_srna_min_samples: 1`); raising that to 2
reduces this risk but can miss contaminants only visible in one size-selection arm.
Low-count clusters below `tss_srna_min_reads` escape these size screens. Compare the
filters separately before combining them, report their losses, and avoid changing
thresholds to maximize a desired treatment difference. Final QC thresholds are descriptive
and may need separate calibration because their TSS regions differ.

## Optional csRNA/input ratio screen

`filtering / tss_min_cs_in_ratio` defaults to 0 (disabled). When enabled, the pipeline
quantifies input libraries over the exact same consensus regions as csRNA libraries,
including their adjusted boundaries. It retains a cluster if at least
`tss_min_ratio_samples` paired comparisons meet the requested ratio:

```
(csRNA_count / csRNA_non_organelle_depth) /
(max(input_count, 1) / input_non_organelle_depth)
```

Depth is `TotalReads - OrganelleReads` from the tag-count accounting, with organelles
defined by `qc / organelle_chroms`. These depths include non-organelle contigs omitted
from `chrom_sizes`, so use consistent references and organelle definitions. The input
floor is one read before depth normalization. This is an enrichment screen, not a
significance test; low counts remain uncertain. A threshold of 2 means twofold
normalized enrichment. It is optional even in the stricter configuration because HOMER
already screens enrichment, and this extra screen can remove weak genuine initiation.

Versions through 0.16.2 used raw count ratios and joined input counts from the initial
region set by reassigned IDs. Results with this option enabled must be regenerated;
old numerical thresholds do not have the same meaning.

## Annotation masks and biological scope

Providing `qc / mirnas` or `qc / trnas` also removes consensus regions overlapping
those annotations on either strand. This can remove primary miRNA initiation or nearby
and antisense promoters as well as processed-RNA contamination. Leave a mask empty if
those loci are in scope, and evaluate contamination using other QC evidence. The current
configuration couples these QC annotations to masking; it does not distinguish mature
processed RNA from primary transcription simply by overlap. The [original csRNA-seq
study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6836739/) includes primary miRNA initiation.
