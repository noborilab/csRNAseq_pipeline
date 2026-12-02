# Why these defaults

This page explains why the defaults and QC thresholds have the values they do, which
neither the schema nor the config comments have room for. It deliberately carries no
measurements, so nothing here depends on a particular dataset; the numbers behind the QC
cutoffs are in [Where the QC cutoffs and TSS-calling thresholds come from](qc-calibration.md),
and the release entries in `CHANGELOG.md` record what prompted each choice at the time.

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

## Why a low learned threshold is a warning, not a failure

A low learned threshold can mean that initiation signal separates poorly from background,
but it also reflects the input library, the annotation and the biology, and it moves
between replicates of one sample. Since it cannot identify a failed library on its own,
`qc / min_log2_fold` only warns, by default when the threshold is below 0 and the caller
therefore accepts calls with less signal than their input. Libraries fail instead on
measurements of the library itself, namely nuclear share, small-RNA depletion and
pre-tRNA reads.

## Why one failed library matters to everything

The consensus set is a union, so a failed library's calls join the shared set and every
other library is then quantified over them, false calls included (see
[What a failed csRNA-seq library looks like](qc-calibration.md#what-a-failed-csrna-seq-library-looks-like)).
That is what `exclude_failed_from_consensus` is for, and `tss_min_reps: 2` is worth
considering alongside it, so that no single library can add a TSS that no other library
supports.

## Why the final QC thresholds are separate from the initial ones

Both QC tables report `csFRiP`, but the initial table measures it against the merged
initial TSS set and the final table against `tss.final.bed`. Every library's `csFRiP`
falls when the set behind it shrinks, purely because the set is smaller, so a threshold
tuned to flag exactly the collapsed libraries in the initial table will flag sound
libraries in the final one. `min_cs_frip_final` and `min_pct_nuclear_final` let you set
the two independently, and each falls back to its initial counterpart when left unset.
(Note that csFRiP is not checked by default, since it did not separate collapsed
libraries from sound ones.)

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
`ModeReadFraction`, the height of that bin, does separate library types, because a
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

## `findcsRNATSS.pl` against `findcsRNATSR.pl`

HOMER's `findcsRNATSS.pl` calls itself a legacy placeholder and points at
`findcsRNATSR.pl`, but the two are the same program; the diff is renames and help text,
and a row-for-row comparison on a full-size library found their output tables identical.
Of the two HOMER callers, the legacy name is the safer choice only because
`findcsRNATSR.pl` ships with an unpatched `use lib` pointing at its author's own install.
