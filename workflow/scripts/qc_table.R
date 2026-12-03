# Layout of the QC tables, shared by qc_initial_tss.R and qc_final_tss.R so that the two
# read the same way. Called on the finished table, after Status has been decided on the
# unrounded numbers.
#
# PosReads and NegReads are dropped (StrandBalance is their ratio, NuclearReads their
# sum, and qc/stats_initial_*.txt keeps both), the columns are put in the order a library
# is processed, and every column holding fractional values is rounded to four significant
# digits. Counts are left alone, and a column the order below does not know goes at the
# end rather than being lost.

QC_COLUMN_ORDER <- c(
    "Sample", "Group", "InputControl",
    # Read flow, from the raw reads to the nuclear tags the TSSs are measured on
    "RawReads", "TrimmedReads", "AlignedReads", "BelowMapqReads", "FilteredOutReads",
    "TotalReads", "OrganelleReads", "NuclearReads", "PctNuclear", "StrandBalance",
    # Read composition
    "P20ReadLength", "MedianReadLength", "P80ReadLength", "ModeReadLength", "ModeReadPct",
    "Freq1A",
    # Signal in the csRNA and input TSSs
    "Log2FoldThreshold", "csRiP", "csFRiP", "csEnrichment", "sRiP", "sFRiP", "sDepletion",
    "TSSDetected", "FinalTSSDetected",
    # Complexity
    "TSSDistinctFrag", "TSSChao1", "TSSSaturation",
    # Uncapped and processed RNA
    "snRNA5pPct", "tRNA5pPct", "PretRNA", "PretRNAPct", "PhosEfficiency",
    "miRNA", "miRNAPct", "miRNADepletion",
    # Replicates
    "MinReplCorrSpearman", "MinReplCorrPearson",
    "Status", "StatusReason", "Warnings"
)

QC_DROPPED_COLUMNS <- c("PosReads", "NegReads")

qc_table <- function(stats) {
    stats <- as.data.frame(stats, stringsAsFactors = FALSE, check.names = FALSE)
    stats <- stats[, setdiff(names(stats), QC_DROPPED_COLUMNS), drop = FALSE]
    known <- intersect(QC_COLUMN_ORDER, names(stats))
    stats <- stats[, c(known, setdiff(names(stats), known)), drop = FALSE]
    for (col in names(stats)) {
        x <- stats[[col]]
        if (is.double(x) && any(is.finite(x) & x != round(x), na.rm = TRUE)) {
            stats[[col]] <- signif(x, 4)
        }
    }
    rownames(stats) <- NULL
    stats
}
