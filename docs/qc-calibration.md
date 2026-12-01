# Where the QC cutoffs and TSS-calling thresholds come from

While optimizing csRNA-seq, we tested various protocol parameters (enzyme treatments, size
selections and amounts of starting RNA) in Arabidopsis, in biological replicates and each
library with a matched input, and sequenced libraries from the shoots of wild-type plants
and of two exosome-deficient mutants, which are impaired in RNA decay and so carry more
unstable transcription. Knowing which libraries had worked, and what the failed ones
looked like, we used them to set the pipeline's QC cutoffs and its TSS-calling thresholds.
This page explains what we learned, so you can judge whether the defaults suit your own
libraries.

## What a failed csRNA-seq library looks like

csRNA-seq works by enriching capped small RNAs, the short transcripts made at
transcription start sites, and depleting everything else. Two of the enzyme treatments we
tested failed at this in both replicates, and the libraries filled up with the RNA they
were meant to remove: microRNAs, tRNA fragments and other uncapped small RNAs, and
organellar reads. Their reads looked much like those of their input (total small RNA)
libraries, and the TSSs called from them fell mostly outside promoters.

Such a library does more harm than its own poor numbers suggest. The pipeline's
consensus is built from every library's calls, so a failed library adds its spurious
calls to the shared set, and every other library is then quantified over them. Before we
excluded them, the failed libraries contributed a third of the final consensus on their
own. Marking them FAIL, together with `filtering / exclude_failed_from_consensus`, keeps
that from happening.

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
  -0.68 to 0.14 for failed ones). It depends on the input library and on the biology as
  much as on the csRNA library: it ranged from 1.0 to 1.9 among sound libraries of the
  protocol tests but from -0.25 to 0.74 among the shoot libraries, was lowest in the decay
  mutants, and differed by 0.5 between two replicates of one sample. A threshold below 0
  still deserves a look, since the caller then accepts calls with less signal than their
  input, so it raises a WARN rather than a FAIL.

A WARN is reported in the `Warnings` column and excludes nothing. Besides a negative
learned threshold, it flags:

- replicates correlating poorly (Spearman below 0.8). Sound replicate pairs correlated at
  0.83 or more, except one pair made from very little RNA, at 0.67;
- a csFRiP well below the rest of the project (by more than 0.15);
- fewer than half of the TSSs detected;
- `NoCapCheck`: a library with neither a usable matched input nor a tRNA annotation, so
  that nuclear share is the only FAIL check left. For libraries called without an input,
  set `qc / trnas`, or a `min_cs_frip` calibrated for your preparation.

## TSS-calling thresholds

The shoot libraries also set the defaults of csrnatss, the TSS caller the pipeline can
use instead of HOMER, and of the consensus:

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

## Limits

These come from one organism and two kinds of failed enzyme treatment, both of which lost
the capped signal. Other kinds of failure (degraded RNA, very low input, adapter problems)
and other organisms may need other measurements or other cutoffs. Before excluding
libraries in a new system, check the cutoffs against libraries you know to be good and
bad.
