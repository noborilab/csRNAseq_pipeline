# csRNA-seq results

Written by [csRNAseq_pipeline](https://github.com/noborilab/csRNAseq_pipeline) v@VERSION@,
which finds transcription start sites (TSSs) in capped small RNA sequencing (csRNA-seq)
libraries and quantifies them across libraries. `run_info.txt` records the software,
references and configuration of the run and the size of its TSS set, and the pipeline's
documentation describes every file in more detail. (Note that a library's name is its
sample name, then `csrna` or `input`, then its replicate.)

## Where to start

| File | Contents |
|---|---|
| `tss.final.bed` | The final TSSs (BED6), one initiation site each, named `TSS_<n>`. |
| `tss.final.raw.txt`, `tss.final.cpm.txt` | Raw tag counts and TMMwsp-normalized CPM of each final TSS in each csRNA library. |
| `tss.regions.bed`, `tss.regions.raw.txt`, `tss.regions.cpm.txt` | TSS regions: final TSSs on one strand close enough to form one promoter-level unit, with their summed counts. `tss.regions.members.txt` gives each TSS's region. |
| `qc_final_cs.txt`, `qc_final_in.txt` | QC of each csRNA and input library. `Status` is `Ok`, `WARN` (see `Warnings`) or `FAIL` (see `StatusReason`). |
| `qc/plots/index.html` | The QC plots, to browse in a web browser. |
| `bw/` | Genome browser tracks, one per strand: `{library}.rpm.{pos,neg}.bw` normalized like `tss.final.cpm.txt` (csRNA libraries), and `{library}.raw.{pos,neg}.bw` raw 5′-end counts (every library). Minus-strand values are negative. |
| `annotation/` | When annotation was enabled: `tss.final.anno.txt` with each TSS's class and nearest feature, and `tss.regions.anno.txt` the same for each TSS region; bidirectional regions; and thick BEDs and shape tables for the TSSs and the regions. |

`norm_factors.txt` holds the TMMwsp factors and the per-million multipliers behind the
CPM tables and normalized tracks, and `tss.final.in.raw.txt` the counts of the final TSSs
in the input libraries.

## Folders

| Folder | Contents |
|---|---|
| `tss/` | Each library's own TSS calls: the caller's table (`.tss.txt`, `.alltss.txt`), its statistics and chosen threshold (`.stats.txt`), a BED of the calls (`.tss.bed`) and the summit of each call (`.tss.summits.txt`). |
| `qc/` | The QC of the merged calls (`qc_initial_*.txt`), read-flow statistics (`stats_initial_*.txt`), replicate correlations, and per-library detail: trimming in `trim/`, alignment and tag counts in `align/`, and 5′-end precision and complexity in `libraries/`. |
| `tagdir/` | A HOMER-style tag directory per library, from which every count was made. |
| `logs/`, `benchmarks/` | Each step's log, and its run time and memory. |

The pipeline's intermediates, which nothing here needs (trimmed reads, alignments, the
merged calls and the consensus before filtering), are in `intermediate/` unless
`files/intermediate_dir` put them elsewhere. They can be deleted once the run is finished
(though rerunning the pipeline afterwards rebuilds the consensus and the steps after it).
