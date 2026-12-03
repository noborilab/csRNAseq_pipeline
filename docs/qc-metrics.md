# QC metrics

`qc/qc_initial_cs.txt` and `qc/qc_initial_in.txt` carry the columns below, measured
against the initial merged TSS set. `qc_final_cs.txt` and `qc_final_in.txt` carry the same
columns with `FinalTSSDetected` in place of `TSSDetected`, and every value re-derived from
`tss.final.bed` rather than copied across. The columns run in the order a library is
processed (read flow, read composition, signal, complexity, uncapped and processed RNA,
replicates, status), and fractional values are rounded to four significant digits after
Status has been decided on the unrounded ones. The sizes of the TSS set, which belong to
the run rather than to a library, are in `run_info.txt`. Before acting on
any of these numbers, please read [Reading these numbers](#reading-these-numbers); the
QC status and the cutoffs behind it are explained in
[Why these defaults](why-these-defaults.md#qc-cutoffs).

## Columns

| Column | Description |
|--------|-------------|
| `Log2FoldThreshold` | The enrichment threshold used to call this library's TSSs, read from `tss/<sample>.stats.txt`. The caller learns it from the data when an annotation is available and otherwise uses `program / homer / tss / default_log2_fold`. Checked by `qc / min_log2_fold`. It reads `NA` when the caller wrote no threshold, which happens for a library with no valid TSSs (HOMER, for one, divides by zero on the way to the promoter-distal fraction and stops its report early); `NA` counts as a failure, and input libraries commonly show it. For a csRNA library with no matched input (`InputControl` other than `matched`) it is always `NA`, and the check is skipped rather than failed. |
| `AlignedReads` | Reads with a primary alignment, counted before filtering. `TrimmedReads` minus this is the number of reads that never aligned. |
| `BelowMapqReads` | Aligned reads discarded by `filtering / alignment_mapq`, in practice the multi-mappers. |
| `FilteredOutReads` | Aligned reads that passed the MAPQ floor and were then discarded by `exclude_flags`, `include_flags`, `min_alignment_length` or `max_mismatch`. |
| `MedianReadLength` | Median length of the reads that reached the tag directory, from the tag directory's length histogram, so it describes the filtered library rather than the trimmer's output. |
| `P20ReadLength`, `P80ReadLength` | 20th and 80th percentiles of the same histogram, which show the shape of the distribution as well as its centre. They are descriptive rather than diagnostic (see [why-these-defaults.md](why-these-defaults.md#what-the-read-length-columns-can-and-cannot-show)). |
| `ModeReadLength` | Commonest read length in the same histogram, the shorter length winning a tie. Weak on its own, since a healthy csRNA library is nearly flat in length; a mode far from the median is a prompt to open the histogram. |
| `ModeReadPct` | Percentage of reads at `ModeReadLength`, the height of the tallest bin. Of the length columns, this is the one that separates library types cleanly, but it largely restates `PctNuclear` and `csFRiP` and nothing sets Status from it. |
| `Freq1A` | Share of A among the first bases of the tags (the genomic base at each 5′ end), weighted by tag count. Initiation favours a purine at +1, so csRNA libraries sit well above input ones (about 0.65 to 0.78 against 0.48 to 0.53 for their inputs on our test libraries). `NA` when the genome FASTA could not be found. |
| `TSSDistinctFrag` | Distinct fragments inside the final TSS set, a fragment being a `(position, strand, length)` triple from the tag directory. It depends on sequencing depth, so it serves as the denominator for the two columns below rather than as something to compare across libraries. Organelle chromosomes are excluded, as for `csFRiP`. |
| `TSSChao1` | Chao1 estimate of fragment-pattern richness from singleton and doubleton counts, under sampling assumptions. It is neither a molecule count nor a substitute for matched-depth validation. |
| `TSSSaturation` | Good's coverage, `1 - singletons/reads`, the estimated chance that the next read comes from a fragment pattern already seen (not the chance of discovering a new molecule or locus). |
| `snRNA5pPct` | Share of the signal within 500 bp of an annotated snRNA 5′ end that sits within 5 bp of it. Requires a stranded `qc / snrnas` but no matched input. A useful cross-check, since Sm-class snRNAs are capped Pol II transcripts, though not specific evidence of enzyme failure. |
| `tRNA5pPct` | The same measurement at mature tRNA 5′ ends, requiring a stranded `qc / trnas`. Signal at processed tRNA ends can be consistent with incomplete removal of 5′-monophosphate RNA, but it also depends on precursor versus mature annotation, processing and mapping. |
| `csFRiP` | Fraction of nuclear reads in csRNA-called TSSs. Not checked by default (`qc / min_cs_frip` is 0), because it overlapped between sound and collapsed libraries; if you set a threshold, calibrate it for your organism, preparation and region set. It does not measure purity directly. |
| `sFRiP` | Fraction of nuclear reads in input-called (small RNA) TSSs. |
| `PctNuclear` | Percentage of tags retained after excluding `qc / organelle_chroms`, from separately recorded pre-exclusion counts. |
| `csEnrichment` | csRNA FRiP over input FRiP, so how enriched the capped initiation signal is over background. |
| `sDepletion` | Inverse ratio of small RNA signal between the csRNA and input libraries. |
| `PretRNAPct` | Pre-tRNA reads over pre-tRNA reads plus reads in TSSs, so contamination per unit of signal rather than per library read. Requires `qc / trnas`. |
| `PhosEfficiency` | Pre-tRNA depletion in csRNA relative to input, a measure of 5′-phosphate removal. |
| `miRNADepletion` | miRNA depletion in csRNA relative to input, an independent measure of phosphorylation efficiency. Requires `qc / mirnas`. |
| `miRNAPct` | miRNA reads over miRNA reads plus reads in TSSs, on the same basis as `PretRNAPct` so the two are directly comparable. |
| `StrandBalance` | Fraction of retained non-organelle tags on the + strand, around 0.5 in csRNA libraries. Large deviations point to adapter contamination, strand bias in library preparation or pile-ups at a few highly expressed loci. Expect looser bounds in input libraries, where small-RNA biology is genuinely strand-skewed. |
| `TSSDetected` | Fraction of merged-set TSSs with at least one tag in this library; low values flag undersequenced libraries. |
| `FinalTSSDetected` | Final tables only. Fraction of `tss.final.bed` TSSs with at least one tag in this library. |
| `Group` | The library's `sample_name`, within which replicates are correlated. csRNA only. |
| `MinReplCorrSpearman` | Lowest Spearman correlation between this sample's TSS counts and those of any other csRNA replicate with the same `sample_name`; `NA` with a single replicate. Sharp drops (below 0.9, say) flag sample swaps and replicate dropouts. csRNA only. |
| `MinReplCorrPearson` | The same on log1p-transformed counts. |
| `Status` | `FAIL` when a FAIL check tripped (nuclear share, small-RNA depletion, pre-tRNA reads, and csFRiP when set), `WARN` when only warnings did, and `Ok` otherwise; see [QC status](configuration.md#qc-status). A FAIL check that applies but cannot be evaluated counts as a failure. csRNA only. |
| `StatusReason` | Comma-separated FAIL checks that tripped. |
| `Warnings` | Comma-separated warnings: `Log2FoldThreshold`, `ReplicateCorrelation`, `csFRiPLow`, `TSSDetected`, `NoCapCheck`. |
| `InputControl` | The library's `input_control` from the sample table: `matched`, `none` (called without an input) or `skip_calling` (not called). Columns computed against the paired input, such as `csEnrichment`, `sDepletion` and `PhosEfficiency`, read `NA` unless this is `matched`. csRNA only. |

## Supporting QC files

| File | Description |
|------|-------------|
| `qc/replicate_correlation.txt` | Pairwise Spearman and Pearson correlations between csRNA replicates of one `sample_name`, for the initial TSS set (`Stage=Initial`) and the filtered set (`Stage=Final`). Empty when no `sample_name` has two or more replicates. |
| `qc/stats_initial_cs.txt`, `qc/stats_initial_in.txt` | Raw alignment and tag counts per library: `RawReads`, `TrimmedReads`, `AlignedReads`, `BelowMapqReads`, `FilteredOutReads`, `TotalReads`, the read-length summary, `OrganelleReads`, `PosReads` and `NegReads`. |
| `qc/align/{sample}.tag_counts.tsv` | Pre-exclusion `TotalReads` and excluded `OrganelleReads`, counted with the configured bam2td options; their difference is the number of tags retained downstream. |
| `tss/{sample}.stats.txt` | The caller's report from TSS calling: cluster counts, the enrichment threshold it chose (`log2 fold vs. input`), and the sizes of the true and false positive sets it chose from. When the caller had no annotation and no RNA-seq, it reports placeholders (100.00% and 0.00%) for the promoter-distal and stable-transcript fractions as if they were measurements, so the pipeline rewrites those two to `na`. |
| `qc/trim/{sample}.trimming.txt` | bfqutils trimming summary; the other files in `qc/trim/` are its read-length, GC, quality, per-position and k-mer tables. |
| `qc/trim/{sample}.collapse.txt` | With `program / collapse_reads`, the reads collapsed, the distinct-sequence records aligned in their place, and how many times the table filled (`Flushes`; see [configuration.md](configuration.md#program--collapse_reads-and-program--collapse_memory_mb)). |
| `qc/align/{sample}.aln.txt` | samtools flagstat on the **filtered** BAM, so it reports 100% mapped for every library and says nothing about what the filters removed; `aln.raw.txt` does. With `program / collapse_reads` it counts distinct sequences rather than reads. |
| `qc/align/{sample}.aln.raw.txt` | Accounting of the unfiltered alignment, counted in the pipe since that alignment never reaches disk. It gives the reads seen, the unmapped, secondary and supplementary ones, and those with a primary alignment, split into below the MAPQ floor, failing the remaining filters, and passing. It ends with a MAPQ histogram and the filter settings in force. With `program / collapse_reads`, every count is still in reads. |
| `qc/align/{sample}.unmapped.sample.fastq.gz`, `qc/align/{sample}.belowmapq.sample.fastq.gz` | Samples of discarded reads, written only when the relevant `program / keep_*_sample` key is above zero (see [configuration.md](configuration.md#program--keep_unmapped_sample-and-program--keep_below_mapq_sample)). |
| `logs/{sample}.aligner.log` | Aligner stderr; for STAR, the rule appends `Log.final.out` to it. |

## Reading these numbers

**The same column name covers different regions in the two files.** `qc_initial_*.txt`
measures `csRiP`, `csFRiP` and `csEnrichment` against the initial merged TSS set, and
`qc_final_*.txt` measures them against `tss.final.bed`. Both are correct, but they are
different measurements, so never join or compare the two files column by column.

**The contamination percentages are relative to the signal, not the library.**
`PretRNAPct` and `miRNAPct` divide contaminant reads by contaminant reads plus reads in
TSSs, so they answer "how much junk per read I care about" rather than "what fraction of
the library is junk". A library-fraction version would be smaller by roughly the csFRiP
factor, which is itself lower in worse libraries, so a contaminated library looks
somewhat worse here than it would on a library-fraction metric.

**Duplication is not a quality measure.** At matched depth, a library that puts more of
its reads into TSSs duplicates more, which is why `TSSDistinctFrag`, `TSSChao1` and
`TSSSaturation` are restricted to the called TSS set. Read them as summaries of fragment
patterns, since without UMIs independent molecules that share both ends cannot be told
apart from PCR copies; [why-these-defaults.md](why-these-defaults.md#why-the-complexity-columns-count-what-they-count)
explains the reasoning.

**Every per-class figure counts uniquely mapping reads only.** They all come from the
filtered BAM, past the MAPQ floor, so `PretRNAPct`, `miRNAPct` and any rRNA figure
measure the uniquely mapping tail of those species rather than their abundance. A
suspiciously low rRNA figure more likely means the rRNA sits in the discarded
multi-mapping fraction (assemblies commonly represent the rDNA arrays as many
near-identical copies); `BelowMapqReads` tells you how large that fraction is, and
`program / keep_below_mapq_sample` will give you the reads to identify.

**QC thresholds and biochemical labels are operational indicators.** `Status=FAIL` means
a configured threshold was crossed, not that all of a library's calls are false.
`PhosEfficiency`, `miRNADepletion`, `snRNA5pPct` and `tRNA5pPct` respond to processing,
annotation, mapping and input composition as well as to enzymatic depletion, so they
neither measure enzyme conversion rates nor identify a failed reaction by themselves;
validate mechanistic interpretations with preparation controls. Likewise, a metric that
did not separate libraries in one small set of conditions (`csEnrichment`, for instance)
may still be informative elsewhere, so read it alongside the paired contamination and
alignment-survival measurements. Annotation masks also restrict biological scope; see
[Annotation masks and biological scope](configuration.md#annotation-masks-and-biological-scope).

**Only the initial `Status` acts on anything.** `collect_consensus_tss` reads
`qc_initial_cs.txt`, so that table's FAIL thresholds are the ones that can change a run,
and `filtering / exclude_failed_from_consensus` is what makes them do so. The final
table's `Status` can use its own thresholds (`qc / min_cs_frip_final` and
`qc / min_pct_nuclear_final`), because it measures something different, and nothing
reads it; a FAIL there is advice only and has had no effect on the TSS set the table
describes.
