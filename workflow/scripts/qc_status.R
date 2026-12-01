# Status of the csRNA libraries, shared by qc_initial_tss.R and qc_final_tss.R.
#
# FAIL marks a technical failure and is the only status exclude_failed_from_consensus
# acts on. Its thresholds are those that separated collapsed libraries from sound ones on two
# Arabidopsis panels: nuclear share (organelle contamination), small-RNA depletion
# against the matched input, and pre-tRNA reads (uncapped RNA), plus csFRiP when a
# minimum is configured. A threshold that applies but cannot be evaluated (NA) fails, since
# an NA is not evidence that the library is sound; a threshold whose data the run lacks (no
# matched input, no tRNA annotation, or an input with no small-RNA calls, which leaves
# sDepletion undefined) does not apply.
#
# WARN is reported and acts on nothing: a learned enrichment threshold below
# min_log2_fold (by default below 0, so calls below their input are accepted), a
# replicate group with a correlation below min_repl_cor, a csFRiP well below the
# project's median, few TSSs detected, and NoCapCheck when neither small-RNA depletion
# nor pre-tRNA reads could be checked (no matched input and no qc/trnas), which leaves
# nuclear share as the only FAIL check. The learned threshold depends on the input library
# and the biology as much as on the csRNA library, so it is not a FAIL check.
#
#   stats:    the csRNA table, with PctNuclear, csFRiP, sDepletion, PretRNAPct (when
#             tRNAs were annotated), Log2FoldThreshold, MinReplCorrSpearman and the
#             detection column
#   p:        snakemake@params (min_pct_nuclear, min_s_depletion, max_pretrna_pct,
#             min_cs_frip, min_log2_fold, min_repl_cor)
#   matched:  logical, the library has a matched input
qc_status <- function(stats, p, matched, detected_col) {
    num <- function(col) {
        if (col %in% names(stats)) suppressWarnings(as.numeric(stats[[col]])) else rep(NA_real_, nrow(stats))
    }
    par <- function(key, default) {
        v <- suppressWarnings(as.numeric(p[[key]]))
        if (!length(v) || is.na(v)) default else v
    }
    fail_if <- function(applies, ok) applies & (is.na(ok) | !ok)
    min_frip <- par("min_cs_frip", 0)
    frip <- num("csFRiP")
    have_trnas <- "PretRNAPct" %in% names(stats)
    sdep <- num("sDepletion")
    has_sdep <- matched & !is.na(sdep)
    fails <- list(
        PctNuclear = fail_if(TRUE, num("PctNuclear") >= par("min_pct_nuclear", 75)),
        sDepletion = fail_if(has_sdep, sdep >= par("min_s_depletion", 3)),
        PretRNAPct = fail_if(have_trnas, num("PretRNAPct") <= par("max_pretrna_pct", 1)),
        csFRiP = fail_if(min_frip > 0, frip >= min_frip)
    )
    thr <- num("Log2FoldThreshold")
    repl <- num("MinReplCorrSpearman")
    det <- num(detected_col)
    frip_median <- if (sum(is.finite(frip)) >= 3) median(frip, na.rm = TRUE) else NA_real_
    warns <- list(
        Log2FoldThreshold = matched & (is.na(thr) | thr < par("min_log2_fold", 0)),
        ReplicateCorrelation = is.finite(repl) & repl < par("min_repl_cor", 0.8),
        csFRiPLow = is.finite(frip) & is.finite(frip_median) & frip < frip_median - 0.15,
        TSSDetected = is.finite(det) & det < 0.5,
        NoCapCheck = !has_sdep & !have_trnas
    )
    tripped <- function(thresholds) {
        m <- do.call(cbind, lapply(thresholds, function(g) rep_len(g, nrow(stats))))
        colnames(m) <- names(thresholds)
        m
    }
    f <- tripped(fails)
    w <- tripped(warns)
    names_of <- function(m) apply(m, 1, function(r) paste(colnames(m)[r], collapse = ","))
    data.frame(
        Status = ifelse(rowSums(f) > 0, "FAIL", ifelse(rowSums(w) > 0, "WARN", "Ok")),
        StatusReason = names_of(f),
        Warnings = names_of(w),
        stringsAsFactors = FALSE
    )
}
