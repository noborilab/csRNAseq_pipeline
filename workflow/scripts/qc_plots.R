# QC plots (rule qc_plots): the panels across libraries as PNGs in qc/plots and in
# summary.pdf, then index.html to browse them together with every library's own panels,
# which rule qc_plots_library draws one job per library. Panels whose data the run does
# not have say so instead of failing.

source(file.path(snakemake@scriptdir, "qc_plots_common.R"))
out_dir <- dirname(snakemake@output[["html"]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

qc <- read_tab(snakemake@input[["qc"]])
nf <- read_tab(snakemake@input[["normfactors"]])
cpm <- read_tab(snakemake@input[["cpm"]])
reg <- read_tab(snakemake@input[["regions"]])
cpm_m <- if (!is.null(cpm)) as.matrix(cpm[, -1, drop = FALSE]) else NULL
logc <- if (!is.null(cpm_m)) log2(cpm_m + 1) else NULL
len_tabs <- setNames(lapply(all_ids, lengths_of), all_ids)

## Summary ---------------------------------------------------------------------------
pdf(snakemake@output[["summary"]], width = 10, height = 7)
thresholds <- c(csFRiP = p[["min_cs_frip"]], PctNuclear = p[["min_pct_nuclear"]],
           sDepletion = p[["min_s_depletion"]], PretRNAPct = p[["max_pretrna_pct"]],
           Log2FoldThreshold = p[["min_log2_fold"]], MinReplCorrSpearman = p[["min_repl_cor"]])
thresholds <- thresholds[!vapply(thresholds, is.null, logical(1))]
if ("csFRiP" %in% names(thresholds) && as.numeric(thresholds[["csFRiP"]]) <= 0) thresholds <- thresholds[names(thresholds) != "csFRiP"]
metrics <- c("TotalReads", "PctNuclear", "csFRiP", "csEnrichment", "sDepletion",
             "Log2FoldThreshold", "FinalTSSDetected", "MinReplCorrSpearman",
             "MedianReadLength", "Freq1A", "StrandBalance", "TSSSaturation", "TSSChao1",
             "miRNAPct", "PretRNAPct", "snRNA5pPct", "tRNA5pPct", "PhosEfficiency")
present <- if (is.null(qc)) character() else
  metrics[metrics %in% names(qc) & vapply(metrics, function(m)
    m %in% names(qc) && any(is.finite(suppressWarnings(as.numeric(qc[[m]])))), logical(1))]
# Spread evenly over pages of at most 9, each sized to its panels (3 across).
npages <- max(1, ceiling(length(present) / 9))
pages <- split(present, ceiling(seq_along(present) / ceiling(length(present) / npages)))
if (!length(pages)) pages <- list(character())
for (page in seq_along(pages)) {
  these <- pages[[page]]
  nrow_p <- max(1, ceiling(length(these) / 3))
  add_panel("Summary", sprintf("summary_metrics_%d", page), sprintf("QC metrics (%d)", page),
    "Each QC metric per csRNA library, red where the library's Status is FAIL and orange where it is WARN; dashed lines are the thresholds.",
    function() {
      if (!length(these)) skip("no QC table")
      op <- par(mfrow = c(nrow_p, min(3, max(1, length(these)))), mar = c(4, 9, 2.5, 1), cex.axis = 0.7)
      on.exit(par(op))
      status_col <- ifelse(qc$Status %in% "FAIL", "firebrick", ifelse(qc$Status %in% "WARN", "orange", "steelblue"))
      for (m in these) {
        v <- suppressWarnings(as.numeric(qc[[m]]))
        g <- if (m %in% names(thresholds)) suppressWarnings(as.numeric(thresholds[[m]])) else NA
        lim <- range(c(0, v, if (is.finite(g)) g), na.rm = TRUE)
        barplot(v, names.arg = qc$Sample, horiz = TRUE, las = 1, main = m, xlim = lim,
                col = status_col, border = NA)
        if (is.finite(g)) abline(v = g, lty = 2)
      }
    }, height = 120 + 300 * nrow_p)
}
add_panel("Summary", "summary_libraries", "Library sizes and normalization",
  "Reads in retained TSSs per csRNA library and the TMMwsp factors (1 is no adjustment).",
  function() {
    if (is.null(nf)) skip("no norm_factors.txt")
    op <- par(mfrow = c(1, 2), mar = c(4, 10, 3, 1)); on.exit(par(op))
    barplot(nf$lib.size / 1e6, names.arg = nf$sample, horiz = TRUE, las = 1, cex.names = 0.7,
            main = "Reads in TSSs (millions)", col = "steelblue")
    barplot(nf$norm.factors, names.arg = nf$sample, horiz = TRUE, las = 1, cex.names = 0.7,
            main = "TMMwsp factor", col = "grey60")
    abline(v = 1, lty = 2)
  })
add_panel("Summary", "summary_lengths", "Read lengths",
  "Read-length distributions of the csRNA and input libraries, and each library's share of reads at 21-24 nt (small RNAs).",
  function() {
    have <- Filter(Negate(is.null), len_tabs)
    if (!length(have)) skip("no tagLengthDistribution.txt")
    layout(matrix(1:3, 3, 1), heights = c(1, 1, 0.9))
    op <- par(mar = c(4, 4, 3, 1)); on.exit({ par(op); layout(1) })
    xmax <- max(vapply(have, function(t) max(c(25, t$len[t$frac > 0])), 0)) + 2
    for (kind in c("csrna", "input")) {
      ids <- intersect(names(have), all_ids[all_types == kind])
      if (!length(ids)) { plot.new(); title(main = kind); next }
      ymax <- max(vapply(ids, function(i) max(have[[i]]$frac[have[[i]]$len %in% 15:xmax]), 0))
      cols <- lib_colours(length(ids))
      plot(NA, xlim = c(15, xmax), ylim = c(0, ymax), xlab = "read length (nt)", ylab = "fraction",
           main = if (kind == "csrna") "csRNA libraries" else "input libraries")
      rect(20.5, 0, 24.5, ymax, col = "grey92", border = NA)
      for (k in seq_along(ids)) lines(have[[ids[k]]]$len, have[[ids[k]]]$frac, col = cols[k], lwd = 1.5)
      legend("topright", ids, col = cols, lty = 1, lwd = 1.5, cex = 0.75, bty = "n",
             ncol = if (length(ids) > 6) 2 else 1)
    }
    srna <- vapply(names(have), function(i) sum(have[[i]]$frac[have[[i]]$len %in% 21:24]), 0)
    par(mar = c(4, 12, 3, 1))
    barplot(srna, horiz = TRUE, las = 1, cex.names = 0.6, main = "share at 21-24 nt",
            xlim = c(0, max(0.05, srna)),
            col = ifelse(all_types[names(srna)] == "input", "grey70", "steelblue"), border = NA)
  }, width = 1100, height = 1300)
add_panel("Summary", "summary_correlation", "Library correlation",
  "Spearman correlation of log2(CPM + 1) over the final TSSs, clustered; replicates should group together.",
  function() {
    if (is.null(logc) || ncol(logc) < 2) skip("fewer than two csRNA libraries")
    cs <- cor(logc, method = "spearman")
    o <- hclust(as.dist(1 - cs))$order
    cs <- cs[o, o]
    n <- ncol(cs)
    op <- par(mar = c(9, 9, 3, 6)); on.exit(par(op))
    lo <- min(cs[lower.tri(cs)])
    image(seq_len(n), seq_len(n), cs, col = hcl.colors(50, "YlOrRd", rev = TRUE), zlim = c(lo, 1),
          axes = FALSE, xlab = "", ylab = "", main = sprintf("Spearman correlation (%.3f to 1)", lo))
    axis(1, seq_len(n), colnames(cs), las = 2, cex.axis = 0.7)
    axis(2, seq_len(n), colnames(cs), las = 1, cex.axis = 0.7)
    if (n <= 16) text(rep(seq_len(n), n), rep(seq_len(n), each = n), sprintf("%.2f", cs), cex = 0.6)
  }, height = 900)
add_panel("Summary", "summary_pca", "PCA",
  "Principal components of log2(CPM + 1) over the 2,000 most variable final TSSs, coloured by sample.",
  function() {
    if (is.null(logc) || ncol(logc) < 3) skip("fewer than three csRNA libraries")
    v <- apply(logc, 1, var)
    x <- logc[order(-v)[seq_len(min(2000, nrow(logc)))], , drop = FALSE]
    pc <- prcomp(t(x))
    ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    grp <- all_names[colnames(logc)]
    cols <- lib_colours(length(unique(grp)))[match(grp, unique(grp))]
    plot(pc$x[, 1], pc$x[, 2], pch = 19, col = cols, xlab = sprintf("PC1 (%.0f%%)", ve[1]),
         ylab = sprintf("PC2 (%.0f%%)", ve[2]), main = "PCA of csRNA libraries")
    text(pc$x[, 1], pc$x[, 2], colnames(logc), pos = 3, cex = 0.6)
  })
add_panel("Summary", "summary_replicates", "Replicate agreement",
  "log2(CPM + 1) of the final TSSs in replicate pairs of the same sample, with their Pearson correlation.",
  function() {
    if (is.null(logc)) skip("no CPM table")
    pairs <- list()
    for (s in unique(all_names[colnames(logc)])) {
      ids <- colnames(logc)[all_names[colnames(logc)] == s]
      if (length(ids) >= 2) for (k in combn(length(ids), 2, simplify = FALSE)) pairs[[length(pairs) + 1]] <- ids[k]
    }
    if (!length(pairs)) skip("no sample with two csRNA libraries")
    pairs <- pairs[seq_len(min(12, length(pairs)))]
    nr <- ceiling(sqrt(length(pairs)))
    op <- par(mfrow = c(nr, ceiling(length(pairs) / nr)), mar = c(4, 4, 2.5, 1)); on.exit(par(op))
    for (pr in pairs) {
      smoothScatter(logc[, pr[1]], logc[, pr[2]], xlab = pr[1], ylab = pr[2], nrpoints = 0,
                    main = sprintf("r = %.3f", cor(logc[, pr[1]], logc[, pr[2]])))
      abline(0, 1, lty = 2)
    }
  }, height = 900)
add_panel("Summary", "summary_detection", "Detection per library",
  "Share of the final TSSs and TSS regions each csRNA library supports at 1 CPM or more.",
  function() {
    if (is.null(cpm_m)) skip("no CPM table")
    d <- rbind(TSSs = colMeans(cpm_m >= 1),
               regions = if (!is.null(reg)) colMeans(as.matrix(reg[, colnames(cpm_m), drop = FALSE]) >= 1) else NA)
    op <- par(mar = c(4, 10, 3, 1)); on.exit(par(op))
    barplot(d, beside = TRUE, horiz = TRUE, las = 1, cex.names = 0.7, xlim = c(0, 1),
            col = c("steelblue", "grey70"), legend.text = rownames(d),
            args.legend = list(x = "bottomright", cex = 0.8, bty = "n"),
            main = "share at >= 1 CPM")
  })
yr_all <- Filter(function(v) length(unlist(v)), setNames(lapply(called, yr_reads), called))
add_panel("Summary", "summary_inr_reads", "Initiator reads per TSS",
  "Cumulative distribution of the share of each called TSS's reads whose 5' end sits on a pyrimidine-purine (YR) initiator, one line per csRNA library, for core and sensitive calls apart, counting TSSs with 10 or more reads: the further right and the steeper the rise, the more initiator-driven the calls. Sensitive calls need a YR share of 0.5 or more by default (-sensitiveMinYRFrac). The dashed line is the YR share of positions 500-1000 bp from the TSSs (the median across libraries), what reads starting at random would give.",
  function() {
    yr <- yr_all
    if (!length(yr)) skip("no YRFrac in shape.txt (needs csrnatss as the caller and a genome)")
    tiers <- yr_tiers(yr)
    cols <- lib_colours(length(yr))
    bg <- median(vapply(names(yr), yr_background, numeric(1)), na.rm = TRUE)
    op <- par(mfrow = c(1, length(tiers)), mar = c(4, 4, 3, 1)); on.exit(par(op))
    for (tier in tiers) {
      plot(NA, xlim = c(0, 100), ylim = c(0, 1), xaxs = "i", yaxs = "i",
           xlab = "reads starting on a YR initiator (%)", ylab = "cumulative fraction of TSSs",
           main = sprintf("csRNA TSSs, %s", tier))
      med <- rep(NA_real_, length(yr))
      for (i in seq_along(yr)) {
        x <- sort(100 * yr[[i]][[tier]])
        if (!length(x)) next
        med[i] <- median(x)
        lines(c(0, x, 100), c(0, seq_along(x) / length(x), 1), type = "s", col = cols[i], lwd = 2)
      }
      if (is.finite(bg)) abline(v = 100 * bg, lty = 2, lwd = 2)
      legend("topleft", inset = 0.01, bg = "white", box.col = NA, cex = 0.75,
        legend = c(sprintf("%s (median %.0f%%)", names(yr), med),
                   if (is.finite(bg)) sprintf("background: %.0f%%", 100 * bg)),
        col = c(cols, if (is.finite(bg)) "black"), lwd = 2, lty = c(rep(1, length(yr)), if (is.finite(bg)) 2))
    }
  }, width = if (length(yr_tiers(yr_all)) > 1) 1700 else 1000)
dev.off()

## Each library's panels, drawn by qc_plots_library, in the order of the sample table
lib_files <- setNames(as.character(snakemake@input[["panels"]]),
                      sub("\\.panels\\.tsv$", "", basename(as.character(snakemake@input[["panels"]]))))
for (id in called) panels <- c(panels, read_panels(lib_files[[id]]))

## Page ---------------------------------------------------------------------------------
esc <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x))
sections <- unique(vapply(panels, `[[`, "", "section"))
anchor <- function(s) gsub("[^A-Za-z0-9_-]", "_", s)
html <- c("<!doctype html>", "<html lang=\"en\"><head><meta charset=\"utf-8\">",
  "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">",
  "<title>csRNA-seq QC plots</title>",
  "<style>body{font-family:system-ui,sans-serif;margin:0;color:#222;background:#fff}",
  "nav{position:fixed;top:0;left:0;bottom:0;width:220px;overflow:auto;background:#f4f4f4;padding:16px;box-sizing:border-box;font-size:14px}",
  "nav a{display:block;color:#245;text-decoration:none;padding:3px 0}main{margin-left:240px;padding:16px 24px;max-width:1100px}",
  "figure{margin:0 0 32px}img{max-width:100%;border:1px solid #ddd}figcaption{color:#555;font-size:14px;margin-top:6px}",
  "h2{border-bottom:1px solid #ddd;padding-bottom:4px;margin-top:40px}",
  "@media (max-width:800px){nav{position:static;width:auto}main{margin-left:0}}</style></head><body>",
  "<nav><strong>csRNA-seq QC</strong>",
  vapply(sections, function(s) sprintf("<a href=\"#%s\">%s</a>", anchor(s), esc(s)), ""),
  "</nav><main><h1>csRNA-seq QC plots</h1>",
  sprintf("<p>%d csRNA and %d input libraries; PDFs: <a href=\"summary.pdf\">summary</a>%s.</p>",
          length(cs_ids), length(in_ids),
          paste0(vapply(called, function(i) sprintf(", <a href=\"%s.pdf\">%s</a>", i, esc(i)), ""), collapse = "")))
for (s in sections) {
  html <- c(html, sprintf("<h2 id=\"%s\">%s</h2>", anchor(s), esc(s)))
  for (pn in Filter(function(x) x$section == s, panels)) {
    html <- c(html, sprintf("<figure><img loading=\"lazy\" src=\"%s\" alt=\"%s\"><figcaption><b>%s.</b> %s</figcaption></figure>",
                            pn$png, esc(pn$title), esc(pn$title), esc(pn$caption)))
  }
}
html <- c(html, "</main></body></html>")
writeLines(html, snakemake@output[["html"]])
write.table(data.frame(section = vapply(panels, `[[`, "", "section"),
                       png = vapply(panels, `[[`, "", "png"),
                       status = vapply(panels, `[[`, "", "status"),
                       reason = vapply(panels, `[[`, "", "reason")),
            file.path(out_dir, "panels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote ", length(panels), " QC panels to ", out_dir, "\n", sep = "")

