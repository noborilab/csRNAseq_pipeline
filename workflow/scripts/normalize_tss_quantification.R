suppressWarnings(suppressMessages(suppressPackageStartupMessages(library(edgeR))))
suppressWarnings(suppressMessages(suppressPackageStartupMessages(library(rtracklayer))))

read_homer_quant <- function(path) {
    df  <- suppressWarnings(suppressMessages(readr::read_tsv(trimws(path))))
    ids <- df[[1]]
    idx <- grep(" Tag Count", colnames(df))
    m   <- as.matrix(df[, idx, drop = FALSE])
    colnames(m) <- basename(gsub(" Tag Count .+", "", colnames(m)))
    rownames(m) <- ids
    m
}

tss <- import(snakemake@input[["bed"]])   # tss.consensus.bed

quant <- as.data.frame(suppressWarnings(suppressMessages(readr::read_tsv(trimws(snakemake@input[["quant"]])))))
tag_cols <- grep(" Tag Count", colnames(quant))
quant_m <- as.matrix(quant[, tag_cols, drop = FALSE])
colnames(quant_m) <- basename(gsub(' Tag Count .+', '', colnames(quant_m)))
rownames(quant_m) <- quant[[1]]

# Libraries marked skip_calling are quantified on the consensus set and normalised like
# the rest, but must not influence anything about the called libraries: they take no
# vote in the CPM or size-composition filters, and the TMM factors below are fitted
# without them. Every library counts as called when the param is absent.
called_ids <- snakemake@params[["called_ids"]]
is_called <- if (is.null(called_ids)) {
    rep(TRUE, ncol(quant_m))
} else {
    colnames(quant_m) %in% strsplit(called_ids, " ", fixed = TRUE)[[1]]
}
if (!any(is_called)) stop("no called csRNA library in the consensus quantification")

# CPM filter on library-size CPM (before TMM, per edgeR best practice). With
# filtering/tss_cpm_level "region" (the default) it judges TSS regions: the consensus
# TSSs are grouped as rule tss_regions groups the final ones (tss_grouping.R, on summits
# and with the width cap; the gene and class splits need the annotation, which comes
# later), and every TSS of a region that passes is kept, so that the weaker initiation
# sites of a well-expressed promoter are not filtered one by one. "site" judges each TSS
# alone.
min_cpm     <- snakemake@params[["min_cpm"]]
min_samples <- snakemake@params[["min_samples"]]
cpm_level   <- snakemake@params[["cpm_level"]]
if (is.null(cpm_level)) cpm_level <- "site"
libsizes <- colSums(quant_m)
level_m  <- quant_m
if (cpm_level == "region") {
    source(file.path(snakemake@scriptdir, "tss_grouping.R"))
    summits <- read.delim(snakemake@input[["summits"]], stringsAsFactors = FALSE)
    region_of <- group_tss(seqnames(tss), strand(tss),
                           summits$Summit[match(mcols(tss)[["name"]], summits$TSS)],
                           start(tss), end(tss),
                           gap = as.integer(snakemake@params[["region_distance"]]),
                           max_width = as.integer(snakemake@params[["region_max_width"]]))
    tss_region <- region_of[match(rownames(quant_m), mcols(tss)[["name"]])]
    level_m <- rowsum(quant_m, tss_region, reorder = FALSE)
}
cpm_lib  <- t(t(level_m) / libsizes) * 1e6
pass     <- rowSums(cpm_lib[, is_called, drop = FALSE] >= min_cpm) >= min_samples
keep     <- if (cpm_level == "region") pass[match(tss_region, as.integer(rownames(level_m)))] else pass
quant_m  <- quant_m[keep, , drop = FALSE]
tss      <- tss[mcols(tss)[["name"]] %in% rownames(quant_m)]
cat("CPM filter (", cpm_level, " level): kept ", sum(keep), " of ", length(keep),
    " consensus TSSs\n", sep = "")

# Read-size composition filters.  Both read tss.consensus.sizes.txt from the
# tss_size_composition rule, so neither needs an extra HOMER run, and both work the same
# way: a cluster is dropped when some measure of its reads exceeds a fraction, in at least
# min_samples libraries that have at least min_reads reads there.
#
# Known-size and top-length concentration screens are empirical indicators of
# processed-RNA contamination. Size selection, trimming and sampling can also narrow
# genuine initiation products; neither screen determines RNA origin or cap state.
srna_sizes       <- trimws(as.character(snakemake@params[["srna_sizes"]]))
srna_sizes       <- if (nzchar(srna_sizes)) strsplit(srna_sizes, "[[:space:]]+")[[1]] else character(0)
max_srna_frac    <- snakemake@params[["max_srna_fraction"]]
srna_min_reads   <- snakemake@params[["srna_min_reads"]]
srna_min_samples <- snakemake@params[["srna_min_samples"]]
top_n            <- snakemake@params[["top_sizes_n"]]
max_top_frac     <- snakemake@params[["max_top_sizes_fraction"]]

# TSS names to keep: those where fewer than min_samples libraries have more than max_frac
# of their reads in the `suffix` measure.  Only libraries with enough reads in a cluster
# get a vote, so a couple of stray reads cannot condemn it.
size_filter <- function(comp, suffix, max_frac, min_reads, min_samples, label, why) {
    read_cols <- grep("\\.reads$", colnames(comp), value = TRUE)
    read_cols <- read_cols[sub("\\.reads$", "", read_cols) %in% colnames(quant_m)[is_called]]
    num_cols  <- sub("\\.reads$", suffix, read_cols)
    if (!length(read_cols) || !all(num_cols %in% colnames(comp))) {
        stop("tss.consensus.sizes.txt lacks the ", suffix, " columns this filter needs (",
             why, " is set). Re-run the size composition rules: delete ",
             "consensus/tss.consensus.sizes.txt. If the missing column is a ",
             "top-n one, check that filtering.tss_top_sizes_n is no greater than ",
             "filtering.tss_top_sizes_max.")
    }
    ids <- intersect(rownames(quant_m), rownames(comp))
    r <- as.matrix(comp[ids, read_cols, drop = FALSE])
    v <- as.matrix(comp[ids, num_cols, drop = FALSE])
    dominated <- (r >= min_reads) & (v / pmax(r, 1)) > max_frac
    keep <- rowSums(dominated) < min_samples
    cat(label, ": kept ", sum(keep), " of ", length(keep), " TSSs\n", sep = "")
    ids[keep]
}

if (length(srna_sizes) > 0 || max_top_frac < 1) {
    comp <- as.data.frame(suppressWarnings(suppressMessages(
        readr::read_tsv(trimws(snakemake@input[["sizes"]]), progress = FALSE))))
    rownames(comp) <- comp[["TSS"]]

    if (length(srna_sizes) > 0) {
        keep_ids <- size_filter(comp, ".srna", max_srna_frac, srna_min_reads,
            srna_min_samples, sprintf(
                "Small-RNA size filter (>%g%% of reads at %s nt in >=%d librar%s with >=%d reads)",
                100 * max_srna_frac, paste(srna_sizes, collapse = "/"), srna_min_samples,
                if (srna_min_samples == 1) "y" else "ies", srna_min_reads),
            "tss_srna_sizes")
        quant_m <- quant_m[keep_ids, , drop = FALSE]
        tss     <- tss[mcols(tss)[["name"]] %in% rownames(quant_m)]
    }

    if (max_top_frac < 1) {
        # top1..topN are all precomputed by tss_size_composition, so tss_top_sizes_n can be
        # retuned without re-reading the tag directories; pick the requested one here.
        keep_ids <- size_filter(comp, paste0(".top", top_n), max_top_frac, srna_min_reads,
            srna_min_samples, sprintf(
                "Top-%d-lengths filter (>%g%% of reads in the %d commonest lengths in >=%d librar%s with >=%d reads)",
                top_n, 100 * max_top_frac, top_n, srna_min_samples,
                if (srna_min_samples == 1) "y" else "ies", srna_min_reads),
            "tss_max_top_sizes_fraction")
        quant_m <- quant_m[keep_ids, , drop = FALSE]
        tss     <- tss[mcols(tss)[["name"]] %in% rownames(quant_m)]
    }
}

# Optional enrichment filter: both counts must describe exactly the same consensus
# regions. Normalize against all retained non-organelle tags, not counts in the
# selected TSS set, so changing that set does not change the depth denominator.
min_cs_in_ratio   <- snakemake@params[["min_cs_in_ratio"]]
min_ratio_samples <- snakemake@params[["min_ratio_samples"]]

if (min_cs_in_ratio > 0) {
    input_table <- as.data.frame(readr::read_tsv(snakemake@input[["quant_in"]],
                                               show_col_types = FALSE))
    quant_in_m <- read_homer_quant(snakemake@input[["quant_in"]])
    if (anyDuplicated(quant[[1]]) || anyDuplicated(input_table[[1]]) ||
        !setequal(quant[[1]], input_table[[1]])) {
        stop("csRNA and input quantification must contain the same unique consensus TSS IDs")
    }
    input_order <- match(quant[[1]], input_table[[1]])
    # HOMER tables share a coordinate convention; compare their location columns
    # directly rather than assuming that sequential TSS IDs identify the same loci.
    if (!identical(unname(as.matrix(quant[, 2:5])),
                   unname(as.matrix(input_table[input_order, 2:5])))) {
        stop("csRNA and input consensus TSS coordinates/strands disagree")
    }
    cs_ids <- strsplit(snakemake@params[["cs_ids"]], " ", fixed = TRUE)[[1]]
    in_ids <- strsplit(snakemake@params[["paired_in_ids"]], " ", fixed = TRUE)[[1]]
    if (length(cs_ids) != length(in_ids)) stop("invalid csRNA/input sample pairing")
    # A library run without an input is paired with "NA" and has no ratio to screen on,
    # so it takes no part here and tss_min_ratio_samples counts paired libraries only.
    # Its clusters are still kept or dropped on what the paired libraries show.
    paired <- in_ids != "NA"
    if (!any(paired)) {
        stop("tss_min_cs_in_ratio is above 0, but no csRNA library has a matched input")
    }
    cs_ids <- cs_ids[paired]
    in_ids <- in_ids[paired]
    if (!all(cs_ids %in% colnames(quant_m)) ||
        !all(in_ids %in% colnames(quant_in_m))) stop("invalid csRNA/input sample pairing")

    nuclear_depth <- function(path, ids) {
        stats <- read.delim(path, check.names = FALSE)
        if (anyDuplicated(stats$Sample) || !all(ids %in% stats$Sample))
            stop("missing or duplicate library depth records")
        depth <- (stats$TotalReads - stats$OrganelleReads)[match(ids, stats$Sample)]
        if (length(depth) != length(ids) || any(!is.finite(depth) | depth <= 0))
            stop("ratio filter requires positive finite non-organelle library depths")
        depth
    }
    cs_depth <- nuclear_depth(snakemake@input[["stats_cs"]], cs_ids)
    in_depth <- nuclear_depth(snakemake@input[["stats_in"]], in_ids)
    # One input read is the explicit denominator floor. This avoids infinite
    # ratios at zero input; it is a screening heuristic, not a significance test.
    ratio_m <- matrix(0, nrow(quant_m), length(cs_ids))
    for (i in seq_along(cs_ids)) {
        ratio_m[, i] <- (quant_m[, cs_ids[i]] / cs_depth[i]) /
            (pmax(quant_in_m[rownames(quant_m), in_ids[i]], 1) / in_depth[i])
    }
    keep_ratio <- rowSums(ratio_m >= min_cs_in_ratio) >= min_ratio_samples
    quant_m <- quant_m[keep_ratio, , drop = FALSE]
    tss <- tss[mcols(tss)[["name"]] %in% rownames(quant_m)]
    cat("Depth-normalized ratio filter: kept ", sum(keep_ratio), " of ",
        length(keep_ratio), " TSSs\n", sep = "")
}

if (!nrow(quant_m)) {
    stop("no TSSs left after filtering. Loosen filtering.tss_min_cpm / tss_min_samples, ",
         "tss_min_cs_in_ratio, or the size-composition filter (tss_srna_sizes / ",
         "tss_max_srna_fraction).")
}

# Row order. The count table arrives sorted on its own key, which need not be the
# consensus BED's order, and tss.final.bed keeps the BED's order all the way through.
# Ordering the counts by that same BED, which is coordinate-sorted and reproducible,
# makes the tables read in genomic order beside the BED and keeps them byte-identical
# between runs. (When annotatePeaks.pl did the counting, its rows came out in a new order
# each run, and cor() drifted in the last bit of a double as it summed them.)
ord <- match(mcols(tss)[["name"]], rownames(quant_m))
if (anyNA(ord) || length(ord) != nrow(quant_m)) {
    stop("the consensus BED and the count matrix disagree after filtering: ",
         length(ord), " clusters in the BED against ", nrow(quant_m), " rows of counts. ",
         "That is a bug in the filtering above rather than anything in the config.")
}
quant_m <- quant_m[ord, , drop = FALSE]

export.bed(tss, snakemake@output[["bed"]])

readr::write_tsv(as.data.frame(cbind(TSS = rownames(quant_m), quant_m)),
    snakemake@output[["raw"]])

y <- DGEList(quant_m, group = gsub('_csrna[0-9]+$', '', colnames(quant_m)))
y_called <- calcNormFactors(y[, is_called], method = 'TMMwsp')
y[['samples']][['norm.factors']][is_called] <- y_called[['samples']][['norm.factors']]
if (any(!is_called)) {
    # A skip_calling library is fitted against the reference the called libraries chose
    # (the one edgeR picks for TMMwsp, the largest sum of square-root counts) and put on
    # their scale. TMMwsp compares each library with the reference alone, so its factor
    # does not depend on the other libraries, and dividing by the geometric mean over the
    # called libraries is the rescaling edgeR applied to them. The called factors above
    # are therefore exactly what a run without these libraries would produce.
    ref <- which(is_called)[which.max(colSums(sqrt(quant_m[, is_called, drop = FALSE])))]
    f <- calcNormFactors(quant_m, method = 'TMMwsp', refColumn = ref)
    y[['samples']][['norm.factors']][!is_called] <-
        f[!is_called] / exp(mean(log(f[is_called])))
}

nf <- y[['samples']]
nf[['sample']] <- rownames(nf)
nf[['final.factors']] <- nf[['norm.factors']] * nf[['lib.size']]
nf[['mult.per.million']] <- (nf[['final.factors']] / 1000000)^-1
readr::write_tsv(nf, snakemake@output[["normfactors"]])

y_cpm <- cpm(y)
readr::write_tsv(as.data.frame(cbind(TSS = rownames(y_cpm), y_cpm)),
    snakemake@output[["norm"]])
