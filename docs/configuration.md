# Configuration

`config/config.yaml` lists every key at its default, and
`config/config_minimal_example.yaml` only the few a first run needs. Snakemake validates
the configuration against `workflow/schemas/config.schema.yaml`, which gives a description
and a default for every key. (The Snakefile reads `config/config.yaml` first, so any key
your own configuration leaves out takes its value from there; a test keeps that file and
the schema's defaults in step.) This page covers the keys where
that description is not enough to decide what to set, and
[why-these-defaults.md](why-these-defaults.md) explains the reasoning behind the defaults
and the QC thresholds.

## `sample_table`

A TSV with three required columns, `sample_name`, `sample_type` and `read_r1`, and four
optional ones, `replicate`, `read_r2`, `input_name` and `input_control`.

- `sample_name`: the base name of the library. Matched csRNA and input libraries share it
  by default, as do replicates of one condition, and normalization groups libraries by it.
- `sample_type`: `csrna` or `input`.
- `read_r1`: the R1 FASTQ file, or several comma-separated files belonging to one sample.
- `replicate`: an integer replicate number, 1 when the column is absent. Matched csRNA and
  input libraries must carry the same value.
- `read_r2`: R2 files for paired-end data. Leave it blank on single-end rows, which lets
  one dataset mix the two.
- `input_name` (csRNA rows only): the `sample_name` of the input library to pair with, for
  when several csRNA conditions share one input. Blank pairs the row with its own
  `sample_name`.
- `input_control` (csRNA rows only): how the library relates to an input. Blank or
  `matched`, the default, requires exactly one paired input, and a csRNA row without one
  stops the run. The other two values are meant for libraries that never had an input,
  such as deposited data from other capped small RNA protocols, and have to be set on
  purpose.
  - `none` calls TSSs without an input. The caller still finds and thresholds clusters but
    applies no input-enrichment filter, so the calls keep small-RNA clusters that a
    matched input would have removed. The library contributes to the consensus like any
    other, and a warning lists such libraries at startup. Its input-derived QC columns
    (`InputCappedPct`, `csEnrichment`, `sDepletion`, `PhosEfficiency`, `miRNADepletion`)
    and `Log2FoldThreshold` read `NA`, so neither the small-RNA depletion check nor the
    learned-threshold warning applies to it. `filtering / tss_min_cs_in_ratio` leaves it out as well,
    so `tss_min_ratio_samples` counts paired libraries only, and a run with no paired
    library at all stops if that ratio filter is on.
  - `skip_calling` maps the library and builds its tag directory, raw bigWigs and
    read-flow statistics, but calls no TSSs and keeps it out of the consensus. It is
    still quantified on the consensus set, with counts, CPMs, a normalization factor and
    bigWigs, but it has no influence on the called libraries: it takes no vote in the CPM
    or size-composition filters, the called libraries' TMMwsp factors are fitted without
    it (its own factor is fitted against the same reference and put on the same scale),
    and it is correlated only with other `skip_calling` libraries of its `sample_name`.
    Every output for the called libraries is therefore identical to a run without it.
    When every csRNA library is `skip_calling`, the run is signal-only and stops after
    the tag directories, raw bigWigs and `qc/stats_initial_*.txt`.

  A `none` or `skip_calling` row that would also match an input row (by `input_name` or
  `sample_name`, and `replicate`) is rejected, because it would be unclear whether that
  input was meant to be used. A run made up entirely of unpaired libraries works too; the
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

Two columns, chromosome name and size in bp, with no header; a samtools fai index works
as is. This file decides which chromosomes survive the whole pipeline, since only those
listed reach the merged TSSs, the consensus set and the bigWigs, so leave organellar and
other non-nuclear chromosomes out of it to exclude them.

## `qc / organelle_chroms`

Chromosomes to drop before building the tag directories used for TSS calling,
quantification and tracks. The names must match the alignment reference exactly, and the
default, `["Pt", "Mt"]`, suits Arabidopsis. The retained BAM is unchanged.

Reads on these chromosomes are counted separately in `qc/align/{sample}.tag_counts.tsv`, with
the same `bam2td` options as the retained tags. `TotalReads` includes them and
`OrganelleReads` records them, so `PctNuclear` stays meaningful and
`TotalReads - OrganelleReads` equals the retained tag count; the read-length and strand
summaries describe the retained tags only. Changing the list rebuilds the tag directories
and everything downstream of them.

```yaml
qc:
  organelle_chroms: ["chrM"]          # human or mouse; [] keeps every chromosome
```

## `program / genome_index`

Path to the aligner's index, a directory for STAR and a file prefix for the other
aligners. If it does not exist and `genome_fasta` is set, the pipeline builds it there.
Keep references unchanged within a project, and when you change the FASTA, use a new
index path and a new output directory.

## `program / star`, `program / bowtie2` and `program / hisat2`

STAR defaults to end-to-end alignment of uniquely mapping reads without splicing:
`align_ends_type: "EndToEnd"`, `align_intron_max: 1` (no splicing) and
`out_filter_multimap_nmax: 1` (unique mappings only). Bowtie2 defaults to
`extra_params: "--sensitive"`, and hisat2 to `extra_params: "--very-sensitive
--no-spliced-alignment --no-softclip"`, so that neither splicing nor soft-clipping can
move a read's 5′ end, which is what marks the TSS.

## `program / collapse_reads` and `program / collapse_memory_mb`

csRNA-seq libraries repeat the same sequences many times over: in one of our test
libraries, the 55 million reads that passed the alignment filters came from under 8 million
distinct positions, and most of the reads that did not pass were multi-mapping fragments
of rRNA and tRNA. With `collapse_reads` on (the default), rule `collapse_reads` writes each
distinct trimmed sequence once, named with the number of reads that had it, the aligner
aligns that, and bam2td counts each alignment as that many reads. bwa ignores base
qualities and places identical sequences identically, so the tag directories, and
everything made from them, come out the same as from aligning every read, while the
aligner's work grows with the number of distinct sequences rather than reads. The read-flow counts in `qc/align/{sample}.aln.raw.txt` are
weighted the same way and so stay in reads.

It applies to bwa-aln and bwa-mem only. bowtie2 and hisat2 score mismatches by base
quality, which collapsed reads no longer carry, and STAR reports its read totals in its own
log, so with those aligners every read is aligned whatever the setting. A few things do
change with collapsing on: a kept BAM (`keep_bam`) holds one record per distinct sequence,
named `<n>_x<count>`, and so does the flagstat in `qc/align/{sample}.aln.txt`; the samples
of discarded reads (`keep_*_sample`) are samples of distinct sequences, with placeholder
qualities.

`collapse_memory_mb` (2048) caps each library's table of distinct sequences. A library with
more distinct sequences than fit is collapsed in several rounds, so some sequences are
aligned more than once; the counts, and so the results, are the same. `qc/trim/{sample}.collapse.txt`
gives the reads in, the records out, and the number of extra rounds (`Flushes`). Several
libraries collapse at once, each declaring this much memory plus a little, so on a shared
node it is worth giving Snakemake the memory it may use, `--resources mem_mb=<MB>`, so that
it does not start more of them than fit.

Turning it on or off in an existing project reruns alignment and everything after it, so
a project begun before version 0.22.0 that should keep its alignments can set
`collapse_reads: false`.

## `program / keep_unmapped_sample` and `program / keep_below_mapq_sample`

How many discarded reads to keep per library from each of the two classes that account
for most of the alignment loss. Both default to 0, which writes nothing.

| Key | File | What it holds |
|---|---|---|
| `keep_unmapped_sample` | `qc/align/{sample}.unmapped.sample.fastq.gz` | reads that never aligned |
| `keep_below_mapq_sample` | `qc/align/{sample}.belowmapq.sample.fastq.gz` | reads that aligned but fell below `filtering / alignment_mapq` |

A large share of a csRNA-seq library can be lost at alignment, and with `keep_bam`,
`keep_trimmed_fastq` and `bwa_aln / keep_sai` all false, neither the aligned nor the
unaligned reads outlast the run, so screening for contaminants afterwards would mean
aligning again. Keeping a few hundred thousand reads of each class costs a few MB.

```yaml
program:
  keep_unmapped_sample: 200000
  keep_below_mapq_sample: 200000
```

The two classes get separate files because they mean opposite things. A read that never
aligned came from something absent from your genome, or is too short or too poor to
place, whereas a read below the MAPQ floor placed fine but placed equally well somewhere
else, which with bwa means MAPQ 0 and a multi-mapper. `BelowMapqReads` is usually the
larger class and the first place to look when a library loses many reads.

Reads in the below-MAPQ sample are written as sequenced, so reverse-strand alignments are
reverse-complemented back. Each sample holds the **first** N reads of its class in the
order the aligner emitted them, which is roughly flowcell order rather than a random draw,
so it will tell you what these reads are but is no basis for quantifying anything. A
library with no reads in a class gets no file, and `qc/align/{sample}.aln.raw.txt` records the
zero. (With STAR, the pipeline adds `--outReadsUnmapped Fastx` to get the unmapped
sample.)

## `program / homer / tagdir / compress`

Off by default. When on, `make_tagdir` gzips each `<chr>.tags.tsv` once it has written the
read-length and 5' base summaries, which shrinks the tag directories to about a sixth of
their size. Every step that reads tags (quantification, bedGraphs, size composition,
complexity) reads the gzipped files directly, and so does csrnatss. The HOMER callers
cannot, so with them `find_tss_initial` unpacks the two tag directories it needs into its
temporary shadow directory for the length of the job, at the cost of a few seconds and
that much temporary disk per job. Results are identical either way. Leave it off if you run HOMER commands by
hand on `results/tagdir`, since those files would first need unpacking
(`gunzip -k results/tagdir/<library>/*.tags.tsv.gz`).

## `program / homer / tss / program` and `sensitive`

The TSS caller's settings sit under `program / homer`, whichever caller runs, since HOMER
was the original one.

`csrnatss`, the default, runs the copy of [csrnatss](https://github.com/noborilab/csrnatss)
vendored in `workflow/tools`, built on the first run (or set `program / csrnatss /
executable` to use an existing binary). It is a C port of HOMER's `findcsRNATSS.pl` that
reproduces HOMER's calls exactly in its compatibility mode. The pipeline runs its default
mode instead, which fixes HOMER's bugs and differs from it in three ways that change the
calls: clusters may be 50 bp apart rather than 200, which separates the initiation sites
of broad promoters; clusters whose median read length is 24 nt or less (small RNAs) are
dropped; and so are spikes, piles of 10 or more reads at one position without a
pyrimidine-purine initiator. It takes a FASTA genome (`genome_fasta`, or `program / homer
/ genome` when that is a FASTA), reads gzipped tag directories without unpacking them,
and uses the size, threshold and GTF settings below. `extra_args` reaches it too, so
`-minDist`, `-coreMinMedianLength` and the other options described in its NOTES.md can be
changed there. (Note that input libraries are always called without these read filters,
since their calls are there to find the small RNAs the filters would remove.)

`sensitive: true` adds csrnatss's sensitive tier: clusters found again without the local
background filter (`-L 0`), kept when most of their reads start on a pyrimidine-purine
initiator, and reported next to the core clusters with a `Tier` column. On our test
libraries it found about a fifth more reproducible TSS loci and some 8,000 new loci
per library, two thirds of which reproduced in the other replicate. Because these
reproduce less often than core calls, with `filtering / tss_merge: summit` a consensus TSS
supported only by sensitive calls needs `filtering / tss_sensitive_min_reps` (2)
libraries of one sample.

### The HOMER callers

`findcsRNATSS.pl` and `findcsRNATSR.pl` run HOMER itself, which then has to be installed,
with `program / homer / genome` set and at least three cores (`findcsRNATSS.pl` always
runs three threads). The two are the same program: `findcsRNATSS.pl` describes itself as
a legacy placeholder and points at `findcsRNATSR.pl`, and their output tables are
identical row for row, so switching changes only file names and labels, which the pipeline
normalizes. In HOMER v5.1, though, `configureHomer.pl` leaves `findcsRNATSR.pl` with a
`use lib` pointing at its author's own install, so it finds `HomerConfig` only when HOMER's
`bin` is on `PERL5LIB`; check that inside your container before choosing it.

```yaml
program:
  homer:
    genome: "tair10"            # or a genome FASTA
    tss:
      program: "findcsRNATSS.pl"
```

## `program / homer / genome`

For the HOMER callers only: a HOMER genome name such as `hg38`, `mm10` or `tair10`,
matching a genome configured in your HOMER installation, or else a path to a FASTA of your
own genome. csrnatss and the rest of the pipeline use `genome_fasta` unless this is a
FASTA.

## `program / homer / tss / gtf`

Gene annotation passed to the TSS caller as `-gtf`, plain or gzipped. It is empty by
default, but csrnatss has no other source of annotation, and neither has HOMER given a
plain genome FASTA (an installed HOMER genome carries its own).

Without an annotation, the caller has no annotated-TSS and exon sets to use as true and
false positives, so it cannot choose an enrichment threshold from the data and falls back
to `default_log2_fold`. The log then reports empty TP and FP sets, and
`tss/<sample>.stats.txt` reports the promoter-distal and stable-transcript fractions as
placeholders, which the pipeline rewrites to `na`. With a GTF, the same library reports
non-empty sets and a threshold learned from its own data. (With the HOMER callers, ignore
the `Skipping TSS assignment (can't find file for genome ...)` line in the log, which comes
from the `annotatePeaks` calls inside HOMER wanting a full HOMER genome directory and
appears either way.)

Supplying an annotation **changes your TSS calls**, so compare a run that has one against
your existing consensus rather than switching over mid-project.

```yaml
program:
  homer:
    tss:
      gtf: "/path/to/annotation.gtf"
```

## `program / homer / tss / pseudo_count`, `default_log2_fold` and `local_fold`

Three calling thresholds are configurable, each defaulting to HOMER's own value, which
csrnatss shares:

- `pseudo_count` (1.0) is added to both sides of the enrichment ratio to stabilize it at
  low coverage. Raising it damps ratios driven by small counts, but no value requires
  nonzero input coverage or guarantees that a cluster passes the other calling criteria.
- `default_log2_fold` (1) is the threshold the caller uses whenever it has no annotation.
- `local_fold` (2) is the local enrichment required during initial TSS identification.

## `filtering / exclude_failed_from_consensus`

The consensus set is a union of every library's calls, so a library that fails QC adds its
calls, including any false ones, to the shared set that everything downstream quantifies.
(Failing QC does not by itself mark individual loci as false.) Set this to `true` to leave
failed libraries out of the union. It defaults to `false`, and the pipeline prints a
warning naming the failed libraries either way.

```yaml
filtering:
  exclude_failed_from_consensus: true
```

Only `FAIL` excludes a library (see [QC status](#qc-status)); `WARN` does not. Consider
`tss_min_reps: 2` alongside it, so that no single library can add a TSS on its own.

## `filtering / tss_merge` and `filtering / tss_merge_distance`

These decide how the libraries' calls become one consensus set. With `summit` (the
default), each call is placed at its summit, the position with the most reads on its
strand (the lowest one on a tie), which rule `tss_summits` reads from the library's tag
directory. Calls whose summits lie within `tss_merge_distance` bp of their neighbours on
the same strand form one group, and a group becomes a TSS when some sample has calls in it
from `tss_min_reps` of its libraries. The TSS's region spans its calls' windows, padded to
150 bp around their centre and cut halfway to the summit of the next TSS on the strand, so
a TSS can be narrower than 150 bp where it meets a neighbour. With `union`, every chain of
overlapping call windows becomes one region instead, which joins neighbouring initiation
sites whenever their windows overlap, and the regions are then padded to 150 bp and
shifted apart.

The default distance of 25 bp comes from replicate summits of the same TSS, which on
our test libraries fall on the same base three times in four and within 25 bp
nine times in ten. On those libraries, with HOMER's calls and `tss_min_reps: 1`, the two
methods compared as follows:

| | `summit` | `union` |
|---|---|---|
| consensus TSSs | 67,446 | 57,290 |
| at annotated TSSs | 44.0% | 43.3% |
| in exon interiors | 4.3% | 4.6% |
| regions holding two annotated TSSs more than 50 bp apart | 15 | 91 |

With `tss_min_reps: 2` the counts were 45,347 and 45,036, and the other measures moved the
same way. Calls spaced more closely than HOMER's 200 bp gain more from summit merging. Note
that switching between the two changes an existing project's consensus set and everything
quantified from it.

## TSS regions: `filtering / tss_region_summit_distance`, `tss_region_max_width`, `tss_region_split_genes` and `tss_region_split_classes`

With summit merging each final TSS is one initiation site, so a broad promoter holds
several TSSs. `tss_regions` groups them into TSS regions and sums their raw counts and
CPMs (already TMMwsp-normalized, so they add up). Use the TSSs for initiation-site
questions such as shape and position, and the regions for promoter-level counts; the
annotation table, when enabled, gives each TSS's region.

A region is built in three steps:

1. **Chaining.** TSSs on one strand are taken in summit order (each TSS's summit is in
   `consensus/tss.consensus.summits.txt` in `intermediate_dir`), and a new region starts wherever the next
   summit lies more than `tss_region_summit_distance` (250 bp) from the previous one.
2. **Gene and location splits.** With annotation enabled, a new region also starts
   wherever the TSS's gene (the gene of its nearest feature, so isoforms of one gene
   count as one) or its location (promoter, intragenic or intergenic) differs from the
   TSS before it, so that a gene's promoter and the TSSs inside its body stay apart. The
   location rather than the pcTSS/ncTSS class, because tssUtils calls a sense TSS just
   downstream of an annotated TSS (outside any annotated 5′ UTR) ncTSS, and splitting on
   that would cut one promoter in two. Each split can
   be turned off with `tss_region_split_genes` or `tss_region_split_classes`, and both are
   ignored without annotation.
3. **Width cap.** A region wider than `tss_region_max_width` (750 bp, from its first window
   start to its last window end) is cut at its widest summit gap, and so is each piece,
   until every piece fits or holds a single TSS. Of equally wide gaps, the one nearest the
   middle of the region is cut. Set it to 0 to leave regions uncut.

Chaining on summits makes the distance mean the same thing for every TSS, however broad
its calls were. (Before, `tss_region_gap` measured between window edges, so its 100 bp
reached summits about 250 bp apart for 150 bp windows and further for broad ones; a config
that still sets it stops with a message, since an old 100 would now chain far less.) The
default of 250 bp groups like the old default, and the cap and the splits then keep each
region to one promoter. On our test libraries, the 102,188 final TSSs of a
csrnatss run with `sensitive: true` formed regions as follows (with each TSS's strongest
position standing in for its summit):

| | Regions | Widest | Over 500 bp | Joining two genes | Multi-TSS promoters split |
|---|---|---|---|---|---|
| window gap 100 bp (before) | 62,976 | 1,818 bp | 2,137 | 1,000 | 10.8% |
| summits within 250 bp | 62,955 | 1,818 bp | 2,155 | 997 | 10.8% |
| ... with the cap and both splits (the defaults) | 66,161 | 750 bp | 1,227 | 0 | 11.1% |
| summits within 200 bp, cap and splits | 68,630 | 750 bp | 695 | 0 | 18.8% |

The last column is the share of genes with two or more protein-coding TSSs in their
promoter whose TSSs fall in more than one region, which is what tighter grouping costs:
summits within 100 bp split 55% of them. The splits themselves cost almost nothing, since
the TSSs they separate belong to different genes, or to a promoter and a gene body.

## `filtering / tss_min_cpm`, `tss_min_samples` and `tss_cpm_level`

This filter runs after quantification and before TMM normalization. A TSS reaches
`tss.final.bed` only if its CPM (counts per million library-size reads, without TMM) is at
least `tss_min_cpm` in at least `tss_min_samples` csRNA samples, and the defaults of 0 and
1 keep every TSS. The library size here is the sum of counts over all consensus TSSs
before filtering, not all sequenced or mapped reads.

```yaml
filtering:
  tss_min_cpm: 1
  tss_min_samples: 2
```

`tss_cpm_level` sets what the filter judges. With `region` (the default), the consensus
TSSs are grouped the way `tss_regions` groups the final ones and their counts summed, and
every TSS of a region that passes is kept, so the weaker initiation sites of a
well-expressed promoter are not filtered away one by one. `site` judges each TSS alone.

## `filtering / tss_srna_sizes` and the read-size composition filter

Abundant processed small RNAs can survive library preparation and be called as TSSs.
Reads concentrated at 21–25 nt can flag plant small-RNA contamination, but read length
alone does not establish an RNA's origin or cap chemistry, and size selection, trimming,
sequencing length and depth all shape the distribution as well. Validate the filter
against known initiation loci and look at the clusters it removes.

List the contaminating lengths in `tss_srna_sizes`, and the pipeline drops a TSS when more
than `tss_max_srna_fraction` of its reads fall in those sizes. Only libraries with at
least `tss_srna_min_reads` reads in the TSS get a vote, and `tss_srna_min_samples` of them
must agree before the TSS goes. The default `[]` disables the filter, and while it is off,
`tss_size_composition` does not read the tag directories at all.

```yaml
filtering:
  tss_srna_sizes: [21, 22, 23, 24, 25]
  tss_max_srna_fraction: 0.5
  tss_srna_min_reads: 100
  tss_srna_min_samples: 1
```

`tss_srna_min_samples: 1` drops a TSS that any single library flags. That is the sensitive
choice when libraries differ in size selection, because a 40–80 nt library cannot see a
24 nt population that a 20–80 nt library shows plainly, and requiring agreement would let
the contaminant through. Raise it to keep a TSS that only one library objects to.

The per-TSS counts are written to `consensus/tss.consensus.sizes.txt` in `intermediate_dir`
whether or not the filter removes anything.

## `filtering / tss_max_top_sizes_fraction` and the top-lengths filter

The size list above only catches contaminants whose length you can name in advance. This
filter needs no list and instead asks how concentrated a cluster is in its commonest read
lengths. Processed RNAs can be concentrated in one or two lengths, whereas many
promoter-derived libraries have broader distributions. It is a heuristic, though, since a
narrow insert distribution does not prove contamination and a focused 5′ initiation site
can still produce RNAs of varied length, so take technical size selection and truncation
into account before applying it.

Set `tss_max_top_sizes_fraction` below 1 to enable it, and `tss_top_sizes_n` to the number
of lengths to add up. The `tss_srna_min_reads` and `tss_srna_min_samples` thresholds
apply here too.

```yaml
filtering:
  tss_top_sizes_n: 2
  tss_max_top_sizes_fraction: 0.8
```

At a weakly expressed TSS the concentration is estimated from very few reads, so the flag
rate depends on depth, which is why `tss_srna_min_reads` defaults to 100. Real
single-locus contaminants are usually very abundant, so this floor still catches them
while ignoring most of the small-sample noise; lower it to around 30 to be more sensitive.

`tss_size_composition` precomputes the share held by the 1 to `tss_top_sizes_max`
(5 by default) commonest lengths, and `normalize_tss_quantification` picks out the one
`tss_top_sizes_n` asks for, so retuning `tss_top_sizes_n` within that bound costs nothing
(it must not exceed it). Only `tss_srna_sizes` and `tss_top_sizes_max` force the tag
directories to be read again.

## Optional csRNA/input ratio screen

`filtering / tss_min_cs_in_ratio` defaults to 0, which disables it. When enabled, the
pipeline quantifies the input libraries over exactly the same consensus regions as the
csRNA libraries, adjusted boundaries included, and keeps a cluster if at least
`tss_min_ratio_samples` paired comparisons reach the requested ratio:

```
(csRNA_count / csRNA_non_organelle_depth) /
(max(input_count, 1) / input_non_organelle_depth)
```

Depth is `TotalReads - OrganelleReads` from the tag-count accounting, with organelles
defined by `qc / organelle_chroms`. These depths include non-organelle contigs left out of
`chrom_sizes`, so keep references and organelle definitions consistent. The input count
is floored at one read before depth normalization, and a threshold of 2 means twofold
normalized enrichment. The screen measures enrichment only and does no significance
testing, so low counts remain uncertain. It stays optional even in the
[stricter configuration](#stricter-discovery-options), because the caller already screens for
enrichment and this extra screen can remove weak genuine initiation. (Results from
versions up to 0.16.2 with this screen enabled need regenerating; see `CHANGELOG.md`.)

## QC status

Set by `qc / min_pct_nuclear`, `min_s_depletion`, `max_pretrna_pct`, `min_cs_frip`,
`min_log2_fold` and `min_repl_cor`.

Each csRNA library is `Ok`, `WARN` or `FAIL`. FAIL marks a technical failure and is the
only status that acts on anything (through `filtering / exclude_failed_from_consensus`).
Its thresholds are those that separated failed test libraries from sound ones, each
with a wide margin:

| threshold | FAIL when | sound | failed |
|---|---|---|---|
| `min_pct_nuclear` | nuclear share below 75 | 79 to 98 | 40 to 69 |
| `min_s_depletion` | small-RNA depletion against the matched input below 3 | 5.3 to 35 | 0.97 to 1.5 |
| `max_pretrna_pct` | pre-tRNA reads (with `qc / trnas`) above 1 | 0.12 to 0.79 | 1.4 to 5.9 |
| `min_cs_frip` | csFRiP below this; 0, the default, turns it off | | |

A threshold that applies but cannot be evaluated fails, while one whose data the run lacks
(no matched input, an input without small-RNA calls, or no tRNA annotation) does not apply. csFRiP and the learned enrichment
threshold overlapped between sound and failed libraries, and the learned threshold depends
on the input library and the biology as well (sound libraries learned anything from -0.25
to 1.9), so neither fails a library by default.

WARN names its reasons in the `Warnings` column and excludes nothing. It flags a learned
threshold below `min_log2_fold` (0, below which calls with less signal than their input
are accepted), a replicate group whose lowest Spearman correlation is below
`min_repl_cor` (0.8), a csFRiP more than 0.15 below the project's median, fewer than half
of the TSSs detected, and `NoCapCheck` when neither small-RNA depletion nor pre-tRNA reads
could be checked, which leaves nuclear share as the only FAIL check. For libraries without
a matched input, set `qc / trnas` or `min_cs_frip` to avoid that.

These thresholds are calibrated on Arabidopsis and on two kinds of failure, loss of the
capped signal and uncapped RNA, as
[Why these defaults](why-these-defaults.md#qc-cutoffs) describes,
so check them against known good and bad libraries of your own. They reach the QC rules as
params, so changing one reruns the QC tables.

## `qc / min_cs_frip_final` and `qc / min_pct_nuclear_final`

The initial and final QC tables both report `csFRiP`, measured against the initial merged
TSS set in one and against `tss.final.bed` in the other, so one cutoff cannot suit both.
Every library's `csFRiP` falls when the consensus set shrinks, purely because the set is
smaller, so a threshold tuned on the initial table flags sound libraries in the final one.
Both keys are unset by default and fall back to `min_cs_frip` and `min_pct_nuclear`.

```yaml
qc:
  min_cs_frip: 0.80         # applies to the initial table, and the consensus through it
  min_cs_frip_final: 0.70   # applies to the final table only
```

Only the initial `Status` feeds `collect_consensus_tss`; see the closing note in
[qc-metrics.md](qc-metrics.md).

## `qc / plots`

On by default. `qc_plots_library` draws each called csRNA library's plots, one job per
library, and `qc_plots` the plots across libraries and `qc/plots/index.html`, a page for
browsing every plot, along with the same plots as PNGs, in `summary.pdf` and in one PDF per
called csRNA library. A plot whose data the run lacks says so: TSS classes, enrichment and the metaplot
need the GTF, the initiator plot needs a genome FASTA and summit merging, and TSS shape
needs csrnatss as the caller. It takes about a minute for a handful of Arabidopsis
libraries.

## `annotation`

Off by default. With `enable: true` and a GTF (`program / homer / tss / gtf`), these rules
annotate the final TSSs into `<output_dir>/annotation`:

- `install_tssutils` installs the copy of [tssUtils](https://github.com/noborilab/tssUtils)
  vendored in `workflow/tools` into the intermediate directory. It needs GenomicFeatures
  and txdbmaker, which the environment files list.
- `tss_shape` runs `csrnatss shape` (built like the other vendored tools) on the final
  TSSs in every csRNA library, scoring each library as its normalized bigWig holds it, and
  writes the thick BEDs and the entropy and diversity tables.
- `tss_region_shape` writes the same thick BEDs and shape table for the TSS regions
  (`annotation/tss.regions.*`, and per library `annotation/bed_thick/{sample}.regions.*`),
  where the thick part marks where initiation concentrates across all of a region's TSSs.
- `annotate_tss_sites` classes each TSS with tssUtils' `annotateTSS` against the GTF's
  transcripts and 5′ UTRs, and gives it the gene of its nearest feature, before the TSS
  regions are built (the gene and class splits read it).
- `annotate_tss` writes that annotation with each TSS's region and CPMs
  (`annotation/tss.final.anno.txt`), and finds the bidirectional non-coding regions and
  their narrow inner-peak versions. It annotates each TSS region the same way, as one
  range, in `annotation/tss.regions.anno.txt`, adding the number of member TSSs (`NTSS`) and
  their classes (`TSSClasses`). A region overlapping an annotated TSS is therefore at a
  promoter even when its strongest TSS sits a little way off, so class fractions counted
  this way lean towards promoters, more so for wide regions. `TopTSS` and `TopTSSClass`
  give the region's strongest TSS (by mean CPM across libraries) and its class, the other
  way to label a region, and `TSSClasses` shows where a region joins TSSs of different
  classes.

`gff3` adds gene symbols from its `Name` attribute. With `te_id_pattern` (a regular
expression for transposable element copy IDs, such as `^AT[1-5CM]TE[0-9]+$` for TAIR),
TSSs at TE copies become `teTSS`, and `te_gene_biotype` (`other` in TAIR12) does the same
for TE genes. `promoter_distance` (200 bp) sets the promoter window, `divergent_distance`
(500 bp) the pairing of opposite-strand TSSs, `bidir_strict_width` the widths kept in
`bidir.filt.minimal_strict.bed`, and `thick_min_cpm` the CPM a TSS needs in a library for
that library's thick BEDs. Enhancers, TSS-enhancer correlations and spreadsheet copies are
left to downstream analysis.

## Annotation masks and biological scope

Providing `qc / mirnas` or `qc / trnas` also removes consensus regions overlapping those
annotations on either strand. Overlap alone cannot tell mature processed RNA from primary
transcription, so besides contamination this can remove primary miRNA initiation and
nearby or antisense promoters. (The
[original csRNA-seq study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6836739/) includes
primary miRNA initiation.) If those loci are in scope, leave the mask empty and judge
contamination from the other QC evidence, since the current configuration cannot use
these annotations for QC without also masking.

## Stricter discovery options

The defaults keep a permissive discovery catalogue. For a study with at least two
biological replicates per condition, the settings below are a starting point to evaluate
rather than a validated preset; merge them into your existing configuration.

```yaml
filtering:
  exclude_failed_from_consensus: true
  tss_min_reps: 2
  tss_min_cpm: 1
  tss_min_samples: 2
  # Optional plant-specific screens; inspect losses at known promoters first.
  tss_top_sizes_n: 2
  tss_max_top_sizes_fraction: 0.8
  tss_srna_sizes: [21, 22, 23, 24, 25]  # mostly redundant with csrnatss, see below
  tss_max_srna_fraction: 0.5
  tss_srna_min_reads: 100
  tss_srna_min_samples: 1
```

These act on the consensus and its counts, so they apply whichever caller you use. With
`sensitive: true`, `tss_min_reps: 2` brings core TSSs up to the two replicates that
sensitive-only TSSs already need. The small-RNA size screen matters most with HOMER:
csrnatss already drops clusters whose median read length is 24 nt or less, which is nearly
the same test made library by library, so after csrnatss the screen mostly catches TSSs
that one library called cleanly but another, with a wider size selection, shows full of
small RNAs.
The top-lengths filter has no counterpart in either caller (csrnatss's spike filter looks
at reads piled on one position, not in one length), and can catch processed fragments
longer than 24 nt that pass the median-length filter.

Calibrate the QC thresholds against known good and bad libraries before using them to
exclude anything (see [QC status](#qc-status)). Note that `tss_min_reps` requires support
within a condition, counted after QC exclusion, so a condition with fewer surviving
libraries contributes no new loci, although its libraries are still quantified at loci
from other conditions. QC exclusion also affects discovery only, and failed libraries
remain in the count matrices, normalization and size-filter voting; for a final biological
analysis, remove rejected libraries from the sample table and rerun into a new output
directory.

`tss_min_samples` counts across all csRNA libraries. With `tss_srna_min_samples: 1` the
size filters can remove a cluster everywhere because of one library, and raising it to 2
lowers that risk but can miss contaminants visible in only one size selection. Clusters
below `tss_srna_min_reads` escape the size filters altogether. Try the filters one at a
time before combining them, report what they remove, and avoid tuning thresholds to
maximize a hoped-for treatment difference.
