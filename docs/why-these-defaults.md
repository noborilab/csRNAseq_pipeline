# Why these defaults

This page explains why the defaults and QC thresholds have the values they do, which
neither the schema nor the config comments have room for, so you can judge whether they
suit your own libraries. Many of them come from test libraries whose outcome we knew; the
release entries in `CHANGELOG.md` record what prompted each choice at the time.

## The test libraries

While optimizing csRNA-seq, we tested various protocol parameters (enzyme treatments, size
selections and amounts of starting RNA) in Arabidopsis, in biological replicates and each
library with a matched input, and sequenced a second set of test libraries, some from
mutants impaired in RNA decay, which carry more unstable transcription. Knowing which
libraries had worked, and what the failed ones looked like, we used them to set the
pipeline's QC cutoffs and its TSS-calling thresholds.

## What a failed csRNA-seq library looks like

csRNA-seq works by enriching capped small RNAs, the short transcripts made at
transcription start sites, and depleting everything else. Two of the enzyme treatments we
tested failed at this in both replicates, and the libraries filled up with the RNA they
were meant to remove: microRNAs, tRNA fragments and other uncapped small RNAs, and
organellar reads. Their reads looked much like those of their input (total small RNA)
libraries, and the TSSs called from them fell mostly outside promoters.

Such a library does more harm than its own poor numbers suggest. The consensus set is a
union, so a failed library's calls join the shared set and every other library is then
quantified over them, false calls included. Before we excluded them, the failed libraries
contributed a third of the final consensus on their own. Marking them FAIL, together with
`filtering / exclude_failed_from_consensus`, keeps that from happening, and
`tss_min_reps: 2` is worth considering alongside it, so that no single library can add a
TSS that no other library supports.

## QC cutoffs

Three measurements separated every failed library from every sound one, each with a clear
margin, and they decide FAIL (see [QC status](configuration.md#qc-status)):

| measurement | sound libraries | failed libraries | FAIL when |
|---|---|---|---|
| `PctNuclear`: share of reads on nuclear chromosomes | 79 to 98 | 40 to 69 | below 75 |
| `sDepletion`: how much less small-RNA signal than the input | 5.3 to 35 | 0.97 to 1.5 | below 3 |
| `PretRNAPct`: pre-tRNA reads per read in TSSs, in % | 0.12 to 0.79 | 1.4 to 5.9 | above 1 |

Each describes the library itself rather than the TSSs called from it. The failed
libraries failed all three, but not in the same way: one treatment left mostly microRNAs,
the other tRNA fragments and organellar reads. Checking all three makes a failure of
either kind hard to miss. `sDepletion` needs a matched input and `PretRNAPct` a tRNA
annotation (`qc / trnas`); a check whose data a run lacks is skipped.

Two measurements we expected to help did not separate them:

- **csFRiP**, the share of reads in called TSSs, overlapped between sound (0.82 to 0.90)
  and failed libraries (0.71 to 0.88): a failed library can still place most of its
  reads in the TSSs called from it. It decides nothing unless you set
  `qc / min_cs_frip`.
- **The learned enrichment threshold**, which the TSS caller chooses for each library to
  separate annotated TSSs from exons, overlapped too (-0.25 to 1.9 for sound libraries,
  -0.68 to 0.14 for failed ones). A low threshold can mean that initiation signal
  separates poorly from background, but it also reflects the input library, the
  annotation and the biology: it ranged from 1.0 to 1.9 among sound libraries of the
  protocol tests but from -0.25 to 0.74 among the second set, was lowest in the decay
  mutants, and differed by 0.5 between two replicates of one sample. Since it cannot
  identify a failed library on its own, `qc / min_log2_fold` only warns, by default when
  the threshold is below 0 and the caller therefore accepts calls with less signal than
  their input.

A WARN is reported in the `Warnings` column and excludes nothing. Besides a negative
learned threshold, it flags:

- replicates correlating poorly (Spearman below 0.8). Sound replicate pairs correlated at
  0.83 or more, except one pair made from very little RNA, at 0.67;
- a csFRiP well below the rest of the project (by more than 0.15);
- fewer than half of the TSSs detected;
- `NoCapCheck`: a library with neither a usable matched input nor a tRNA annotation, so
  that nuclear share is the only FAIL check left. For libraries called without an input,
  set `qc / trnas`, or a `min_cs_frip` calibrated for your preparation.

## Why the final QC thresholds are separate from the initial ones

Both QC tables report `csFRiP`, but the initial table measures it against the merged
initial TSS set and the final table against `tss.final.bed`. Every library's `csFRiP`
falls when the set behind it shrinks, purely because the set is smaller, so a threshold
tuned to flag exactly the collapsed libraries in the initial table will flag sound
libraries in the final one. `min_cs_frip_final` and `min_pct_nuclear_final` let you set
the two independently, and each falls back to its initial counterpart when left unset.
(Note that csFRiP is not checked by default, since it did not separate collapsed
libraries from sound ones.)

## TSS-calling thresholds

The second set of test libraries also set the defaults of csrnatss, the pipeline's TSS
caller, and of the consensus:

- csrnatss drops clusters whose median read length is 24 nt or less, the size of the
  small RNAs that made up the failed libraries and most input-library calls, and spikes:
  10 or more reads piled on one position without a pyrimidine-purine initiator.
- Its sensitive tier (`program / homer / tss / sensitive`), which calls TSSs without the
  local background filter, keeps only clusters whose reads mostly start on a
  pyrimidine-purine initiator; among the extra clusters this separated likely TSSs from
  noise in exon interiors. It added about a fifth more reproducible TSSs.
- Replicate summits of the same TSS fell on the same base three times in four and within
  25 bp nine times in ten, which set `filtering / tss_merge_distance`.

csrnatss's NOTES.md has the details.

## Why an annotation matters so much

Without an annotation, from `program / homer / tss / gtf` (or, with the HOMER callers, an
installed HOMER genome), the TSS caller has no annotated TSSs and no exons to use as true
and false positives,
so it cannot choose an enrichment threshold from the data. It falls back to
`default_log2_fold` and says so only in passing:

```
Total TP (tss) regions: 0     Total FP (exon) regions: 0
Maximum CDF difference: -10000000000
Using the default input threshold (1)
```

With an annotation, the same library reports non-empty sets and a threshold taken from
its own data. The pipeline's synthetic test genome, for instance, gives:

```
Custom annotation GTF file: .../annotation.gtf (using transcript_id)
Total TP (tss) regions: 15     Total FP (exon) regions: 5
Maximum CDF difference: 0.8
log2 fold vs. input: 0.415031488137169
```

The TP and FP counts are what tell you whether an annotation took effect. (With the HOMER
callers you can ignore the `Skipping TSS assignment (can't find file for genome ...)`
line, which appears either way; it comes from the `annotatePeaks` calls inside HOMER
wanting a full HOMER genome directory for their own TSS-distance annotation.)

## Why the size filters use read length

Processed small RNAs can survive the preparation and contribute clusters that look like
initiation. Concentration in the expected small-RNA lengths is a useful screen for them,
especially in contaminated libraries, where csRNA/input enrichment becomes less
informative. It is not a direct assay of cap state or RNA origin, though, and size
selection and trimming can narrow the observed lengths of genuine initiation products
too.

The second, list-free filter (the top-lengths filter) can flag concentrated RNA
populations whose sizes are not in `tss_srna_sizes`. It relies on promoter-derived
libraries usually spanning a range of lengths, which is an empirical pattern rather than
a universal property of initiation; a focused start site and a narrow insert-length
distribution are different measurements.

The default floor of 100 reads (`tss_srna_min_reads`) keeps estimates from becoming
unstable at low depth, at the cost of leaving weak contaminants unfiltered. Both size
filters are disabled by default, and before enabling them it is worth checking how
many independently supported initiation sites they remove.

## What the read-length columns can and cannot show

`MedianReadLength` is the stable summary. `P20ReadLength` and `P80ReadLength` describe
the shape of the distribution, but neither they nor the spread between them separate
library types, because size selection moves every percentile together. The comparison
that works is a csRNA library against its own matched input.

`ModeReadLength` says little on its own, since a healthy csRNA library is nearly flat in
length and the winning bin flips between replicates of the same condition.
`ModeReadPct`, the height of that bin, does separate library types, because a
library made largely of one processed species concentrates in a few lengths while
initiation spread over thousands of promoters does not. Nothing sets Status from it,
both because it is a shape statistic rather than a measurement of purity and because it
largely restates `PctNuclear` and `csFRiP`.

## Why the complexity columns count what they count

A duplicate rate is not a quality measure. At matched depth, duplication reflects
complexity and concentration together, since reads pile up where the signal is, so a
library that puts more of its reads into TSSs duplicates more, and the least duplicated
library in a set can easily be the worst one because its reads scatter over degradation
background.

The complexity columns therefore count fragments inside the final TSS set only, and this
choice decides the answer rather than refining it: measured genome-wide, a library of
scattered background has more distinct positions than a good one and can rank highest,
whereas restricted to called TSSs the ranking becomes usable. A fragment is a
`(position, strand, length)` triple rather than a 5′ position alone, because one position
in a TSS carries several distinct lengths, and counting positions would treat much of the
genuine diversity as duplication. Identical coordinates can still come from independent
molecules as well as PCR copies, so without UMIs these columns estimate fragment-pattern
diversity, not molecule counts.

Chao1 stands in for a depth-matched count, because matching depth means cutting every
library down to the shallowest one, which either discards most of a good library's data
or leaves the libraries most worth judging without an answer. Neither Chao1 nor Good's
coverage replaces matched-depth comparisons or a library-complexity experiment, though,
and nothing sets Status from any of the three columns, partly because Chao1 still
inflates for background-heavy libraries and partly because saturation restates purity to
a degree.

## What the 5′-end columns can show

Sm-class snRNAs are capped Pol II transcripts, so the concentration of signal at their
annotated 5′ ends (`snRNA5pPct`) is a useful cross-check. Lower precision is compatible
with degradation background or failed depletion, but it can also reflect annotation and
RNA processing, so it is not a specific diagnosis of phosphatase failure. Signal at tRNA
ends (`tRNA5pPct`) can provide complementary evidence, subject to mature versus precursor
annotation and mapping bias. Neither sets Status, and their diagnostic value has to be
established in the organism and library preparation being studied, alongside the matched
input and preparation controls.

## Why keeping samples of discarded reads is worth the disk

A large share of a csRNA-seq library can be lost at alignment, and with `keep_bam`,
`keep_trimmed_fastq` and `bwa_aln / keep_sai` all false, neither the aligned nor the
unaligned reads survive the run, so finding out what those reads were means aligning
everything again.

The pipeline keeps the two classes of discarded read apart because they mean opposite
things. A read that never aligned came from something absent from your genome, or is too
short or too poor to place. A read below the MAPQ floor placed perfectly well, but
equally well somewhere else, which with bwa means MAPQ 0 and a multi-mapper. The
below-MAPQ class is usually the larger, and repetitive families are the usual
explanation; assemblies commonly represent the rDNA arrays as many near-identical copies,
so rRNA reads cannot be placed uniquely and never reach the filtered BAM. This is also
why an rRNA percentage computed from the filtered BAM can come out implausibly low.

## `findcsRNATSS.pl` against `findcsRNATSR.pl`

HOMER's `findcsRNATSS.pl` calls itself a legacy placeholder and points at
`findcsRNATSR.pl`, but the two are the same program; the diff is renames and help text,
and a row-for-row comparison on a full-size library found their output tables identical.
Of the two HOMER callers, the legacy name is the safer choice only because of how HOMER
v5.1 installs them: `configureHomer.pl` rewrites the `use lib` line of `findcsRNATSS.pl` to
point at your install, but `findcsRNATSR.pl` keeps the one pointing at its author's own
install, so it finds `HomerConfig` only when HOMER's `bin` is on `PERL5LIB`. (Other HOMER
versions may differ, so check the third line of the script in yours.)

## Limits

The QC cutoffs and TSS-calling thresholds come from one organism and two kinds of failed
enzyme treatment, both of which lost the capped signal. Other kinds of failure (degraded
RNA, very low input, adapter problems) and other organisms may need other measurements or
other cutoffs. Before excluding libraries in a new system, check the cutoffs against
libraries you know to be good and bad.
