suppressWarnings(suppressMessages(suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
})))

# QC plots: one PNG per panel in qc/plots, the same panels in summary.pdf and one PDF per
# called csRNA library, and index.html to browse the PNGs. Panels whose data the run
# does not have (no GTF, no genome FASTA, merging by union) say so instead of failing.

p <- snakemake@params
out_dir <- dirname(snakemake@output[["html"]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
split_ws <- function(x) if (is.null(x) || !nzchar(x)) character() else strsplit(x, " ", fixed = TRUE)[[1]]
all_ids <- split_ws(p[["ids"]])
all_names <- setNames(split_ws(p[["sample_names"]]), all_ids)
all_types <- setNames(split_ws(p[["sample_types"]]), all_ids)
called <- split_ws(p[["called"]])
controls <- setNames(split_ws(p[["controls"]]), called)
cs_ids <- all_ids[all_types == "csrna"]
in_ids <- all_ids[all_types == "input"]

panels <- list()
skip <- function(why) stop(structure(class = c("skip", "error", "condition"),
                                     list(message = why, call = NULL)))
# Draws fun as <key>.png and into the open PDF, and records it for the page.
add_panel <- function(section, key, title, caption, fun, width = 1000, height = 700) {
  status <- "drawn"
  reason <- ""
  draw <- function() {
    tryCatch(fun(), error = function(e) {
      status <<- if (inherits(e, "skip")) "skipped" else "failed"
      reason <<- conditionMessage(e)
      plot.new()
      title(main = title)
      text(0.5, 0.5, paste0(if (status == "failed") "Failed: " else "Not available: ", reason), cex = 1.1)
    })
  }
  pdf_dev <- dev.cur()
  png(file.path(out_dir, paste0(key, ".png")), width = width, height = height, res = 110,
      type = "cairo")
  draw()
  dev.off()
  dev.set(pdf_dev)
  draw()
  panels[[length(panels) + 1]] <<- list(section = section, title = title,
                                        caption = caption, png = paste0(key, ".png"),
                                        status = status, reason = reason)
}
read_tab <- function(path) {
  if (!file.exists(path) || file.size(path) == 0) return(NULL)
  read.delim(path, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
}
lib_colours <- function(n) hcl.colors(max(n, 2), "Dark 3")[seq_len(n)]

qc <- read_tab(snakemake@input[["qc"]])
nf <- read_tab(snakemake@input[["normfactors"]])
cpm <- read_tab(snakemake@input[["cpm"]])
reg <- read_tab(snakemake@input[["regions"]])
cpm_m <- if (!is.null(cpm)) as.matrix(cpm[, -1, drop = FALSE]) else NULL
logc <- if (!is.null(cpm_m)) log2(cpm_m + 1) else NULL

lengths_of <- function(id) {
  t <- read_tab(file.path(p[["tagdir_dir"]], id, "tagLengthDistribution.txt"))
  if (is.null(t)) return(NULL)
  data.frame(len = as.numeric(t[[1]]), frac = as.numeric(t[[2]]))
}
len_tabs <- setNames(lapply(all_ids, lengths_of), all_ids)

dinucs <- as.vector(t(outer(c("A", "C", "G", "T"), c("A", "C", "G", "T"), paste0)))
# Share of each called TSS's reads that start on a YR initiator (csrnatss's shape.txt,
# TSSs with 10 or more reads), split by the Tier column csrnatss -sensitive writes (every
# call is core without it), and the YR share of the flanks 500-1000 bp away in the
# caller's frequency table, what reads starting at random would give.
yr_reads <- function(lib) {
  f <- file.path(p[["tss_dir"]], paste0(lib, ".shape.txt"))
  t <- read_tab(file.path(p[["tss_dir"]], paste0(lib, ".tss.txt")))
  if (!file.exists(f) || is.null(t)) return(NULL)
  sh <- read.delim(f, comment.char = "#", check.names = FALSE)
  tier <- if ("Tier" %in% names(t)) t$Tier else rep("core", nrow(t))
  sh$tier <- tier[match(sh[[1]], t[[1]])]
  sh <- sh[!is.na(sh$tier) & suppressWarnings(as.numeric(sh$reads)) >= 10, ]
  x <- suppressWarnings(as.numeric(sh$YRFrac))
  ok <- is.finite(x)
  split(x[ok], factor(sh$tier[ok], levels = c("core", "sensitive")))
}
yr_tiers <- function(yr) {
  Filter(function(t) any(vapply(yr, function(v) length(v[[t]]) > 0, logical(1))),
         c("core", "sensitive"))
}
yr_background <- function(lib) {
  freq <- read_tab(file.path(p[["tss_dir"]], paste0(lib, ".tss.txt.freq.tsv")))
  cols <- paste(dinucs, "frequency")
  if (is.null(freq) || !all(cols %in% names(freq))) return(NA_real_)
  b <- colMeans(freq[abs(as.numeric(freq[[1]])) >= 500, cols], na.rm = TRUE)
  sum(b[paste(c("CA", "CG", "TA", "TG"), "frequency")]) / sum(b)
}
# 2% bins centred on even percentages, so the fractions small TSSs produce (1/2, 3/4, 1)
# fall mid-bin rather than on an edge
yr_breaks <- seq(-1, 101, by = 2)
yr_hist <- function(x) hist(100 * x, breaks = yr_breaks, plot = FALSE)$counts / length(x)

## Summary ---------------------------------------------------------------------------
pdf(snakemake@output[["summary"]], width = 10, height = 7)
thresholds <- c(csFRiP = p[["min_cs_frip"]], PctNuclear = p[["min_pct_nuclear"]],
           sDepletion = p[["min_s_depletion"]], PretRNAPct = p[["max_pretrna_pct"]],
           Log2FoldThreshold = p[["min_log2_fold"]], MinReplCorrSpearman = p[["min_repl_cor"]])
thresholds <- thresholds[!vapply(thresholds, is.null, logical(1))]
if ("csFRiP" %in% names(thresholds) && as.numeric(thresholds[["csFRiP"]]) <= 0) thresholds <- thresholds[names(thresholds) != "csFRiP"]
metrics <- c("TotalReads", "PctNuclear", "csFRiP", "csEnrichment", "sDepletion",
             "Log2FoldThreshold", "NFinalTSS", "FinalTSSDetected", "MinReplCorrSpearman",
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

## Per library ---------------------------------------------------------------------------
gtf_tss <- NULL
if (nzchar(p[["gtf"]])) {
  gtf_tss <- tryCatch({
    g <- import(p[["gtf"]], format = "gtf")
    ex <- g[g$type == "exon" & !is.na(g$transcript_id)]
    tr <- unlist(range(split(ex, ex$transcript_id)))
    unique(resize(tr, 1, fix = "start"))
  }, error = function(e) NULL)
}
# The genome FASTA, indexed through a symlink in a temporary directory when it has no
# .fai of its own, so a read-only genome works too.
fasta <- p[["fasta"]]
have_fasta <- nzchar(fasta) && file.exists(fasta)
if (have_fasta && !file.exists(paste0(fasta, ".fai"))) {
  have_fasta <- tryCatch({
    link <- file.path(tempfile("genome"), basename(fasta))
    dir.create(dirname(link))
    file.symlink(normalizePath(fasta), link)
    Rsamtools::indexFa(link)
    fasta <- link
    TRUE
  }, error = function(e) FALSE)
}

profile <- function(bw_sense, bw_anti, sites, flank = 1000L, bin = 10L) {
  set.seed(1)
  if (length(sites) > 20000) sites <- sites[sort(sample(length(sites), 20000))]
  keep <- as.character(seqnames(sites)) %in% seqlevels(BigWigFile(bw_sense))
  sites <- sites[keep]
  if (!length(sites)) skip("no annotated TSS on the bigWig's chromosomes")
  win <- trim(suppressWarnings(promoters(sites, upstream = flank, downstream = flank + 1L)))
  win <- win[width(win) == 2L * flank + 1L]
  sums <- list(sense = numeric(2L * flank + 1L), anti = numeric(2L * flank + 1L))
  for (str in c("+", "-")) {
    w <- win[strand(win) == str]
    if (!length(w)) next
    files <- if (str == "+") c(sense = bw_sense, anti = bw_anti) else c(sense = bw_anti, anti = bw_sense)
    for (k in names(files)) {
      cov <- import(files[[k]], which = w, as = "RleList")
      for (chr in unique(as.character(seqnames(w)))) {
        r <- ranges(w[seqnames(w) == chr])
        m <- abs(as.matrix(Views(cov[[chr]], r)))
        if (str == "-") m <- m[, ncol(m):1, drop = FALSE]
        sums[[k]] <- sums[[k]] + colSums(m)
      }
    }
  }
  n <- length(win)
  bins <- (seq_len(2L * flank + 1L) - 1L) %/% bin
  list(x = tapply(seq(-flank, flank), bins, mean),
       sense = tapply(sums$sense / n, bins, mean), anti = tapply(sums$anti / n, bins, mean), n = n)
}

for (id in called) {
  pdf(file.path(out_dir, paste0(id, ".pdf")), width = 10, height = 7)
  ctl <- controls[[id]]
  tss_tab <- read_tab(file.path(p[["tss_dir"]], paste0(id, ".tss.txt")))
  add_panel(id, paste0(id, "_lengths"), "Read lengths",
    "Read-length distribution of the csRNA library and its matched input; small RNAs fall at 21-24 nt (shaded).",
    function() {
      a <- len_tabs[[id]]
      if (is.null(a)) skip("no tagLengthDistribution.txt")
      b <- if (!is.na(ctl) && ctl != "NA") len_tabs[[ctl]] else NULL
      xmax <- max(c(25, a$len[a$frac > 0], if (!is.null(b)) b$len[b$frac > 0])) + 2
      ymax <- max(c(a$frac[a$len %in% 15:xmax], if (!is.null(b)) b$frac[b$len %in% 15:xmax]))
      plot(NA, xlim = c(15, xmax), ylim = c(0, ymax), xlab = "read length (nt)", ylab = "fraction", main = id)
      rect(20.5, 0, 24.5, ymax, col = "grey92", border = NA)
      lines(a$len, a$frac, col = "steelblue", lwd = 2)
      if (!is.null(b)) lines(b$len, b$frac, col = "grey40", lwd = 2)
      legend("topright", c("csRNA", if (!is.null(b)) paste("input:", ctl)), col = c("steelblue", "grey40"),
             lwd = 2, bty = "n")
    })
  add_panel(id, paste0(id, "_classes"), "TSS classes",
    "Annotation class of each called TSS (from the caller with the GTF), and its distance to the nearest annotated TSS.",
    function() {
      if (is.null(tss_tab) || !"annotation" %in% names(tss_tab)) skip("no TSS table")
      cls <- table(tss_tab$annotation)
      if (length(cls) <= 1) skip("no GTF annotation")
      op <- par(mfrow = c(1, 2), mar = c(4, 11, 3, 1)); on.exit(par(op))
      barplot(sort(cls), horiz = TRUE, las = 1, col = "steelblue", main = sprintf("%d TSSs", nrow(tss_tab)))
      d <- suppressWarnings(as.numeric(tss_tab[["Closest TSS distance"]]))
      d <- d[is.finite(d)]
      par(mar = c(4, 4, 3, 1))
      if (!length(d)) { plot.new(); return(invisible()) }
      hist(d[abs(d) <= 1000], breaks = 80, col = "grey70", border = NA, xlab = "distance to annotated TSS (bp)",
           main = sprintf("%.0f%% within 200 bp", 100 * mean(abs(d) <= 200)))
    })
  add_panel(id, paste0(id, "_enrichment"), "Enrichment over input",
    "Cumulative distributions of the csRNA/input log2 ratio at annotated TSSs and at exons; the dashed line is the learned threshold.",
    function() {
      t <- read_tab(file.path(p[["tss_dir"]], paste0(id, ".inputDistribution.txt")))
      if (is.null(t)) skip("no input distribution (needs a matched input and the GTF)")
      x <- as.numeric(t[[1]])
      plot(x, as.numeric(t[[2]]), type = "l", col = "steelblue", lwd = 2, ylim = c(0, 1),
           xlab = "csRNA/input log2 ratio", ylab = "cumulative fraction (from high ratios)", main = id)
      lines(x, as.numeric(t[[3]]), col = "firebrick", lwd = 2)
      thr <- if (!is.null(qc)) suppressWarnings(as.numeric(qc$Log2FoldThreshold[qc$Sample == id])) else NA
      if (length(thr) && is.finite(thr)) abline(v = thr, lty = 2)
      legend("right", c("annotated TSSs", "exons"), col = c("steelblue", "firebrick"), lwd = 2, bty = "n")
    })
  freq <- read_tab(file.path(p[["tss_dir"]], paste0(id, ".tss.txt.freq.tsv")))
  add_panel(id, paste0(id, "_initiator"), "Initiator at summits",
    "Dinucleotide at -1/+1 of each TSS summit against the background 500-1000 bp away; pyrimidine-purine (YR) initiators dominate a good library.",
    function() {
      bed <- file.path(p[["bed_dir"]], paste0(id, ".tss.bed"))
      sm <- file.path(p[["bed_dir"]], paste0(id, ".tss.summits.txt"))
      if (!file.exists(sm)) skip("no summits (filtering/tss_merge: union)")
      if (!have_fasta) skip("no genome FASTA")
      b <- read.delim(bed, header = FALSE, comment.char = "#")
      s <- read.delim(sm, header = FALSE)
      pos <- s[[2]][match(seq_len(nrow(b)), s[[1]])]
      minus <- b[[6]] == "-"
      gr <- GRanges(b[[1]], IRanges(ifelse(minus, pos, pos - 1), width = 2))
      ok <- as.character(seqnames(gr)) %in% as.character(seqnames(Rsamtools::scanFaIndex(fasta))) &
        start(gr) > 0
      seqs <- Rsamtools::scanFa(Rsamtools::FaFile(fasta), gr[ok])
      seqs[minus[ok]] <- Biostrings::reverseComplement(seqs[minus[ok]])
      obs <- table(factor(toupper(as.character(seqs)), levels = dinucs))
      obs <- obs / sum(obs)
      bg <- if (!is.null(freq)) {
        far <- abs(as.numeric(freq[[1]])) >= 500
        cols <- paste(dinucs, "frequency")
        if (all(cols %in% names(freq))) colMeans(freq[far, cols], na.rm = TRUE) else NULL
      }
      if (!is.null(bg)) bg <- bg / sum(bg)
      yr <- c("CA", "CG", "TA", "TG")
      barplot(rbind(obs, if (!is.null(bg)) bg), beside = TRUE, names.arg = dinucs, las = 2,
              col = c("steelblue", "grey75")[seq_len(1 + !is.null(bg))],
              legend.text = c("summits", if (!is.null(bg)) "background"),
              args.legend = list(bty = "n"), ylab = "fraction",
              main = sprintf("%s: YR %.0f%% of summits", id, 100 * sum(obs[yr])))
    })
  add_panel(id, paste0(id, "_inr_reads"), "Initiator reads per TSS",
    "Share of each call's reads whose 5' end sits on a pyrimidine-purine (YR) initiator, for the core and sensitive csRNA TSSs (outlines) and the clusters called in the matched input (grey, mostly small RNAs rather than TSSs), each as a fraction of its own set, counting those with 10 or more reads. Sensitive calls need a YR share of 0.5 or more by default (-sensitiveMinYRFrac). The dashed line is the YR share of positions 500-1000 bp from the TSSs, what reads starting at random would give.",
    function() {
      cs <- yr_reads(id)
      if (!length(unlist(cs))) skip("no YRFrac in shape.txt (needs csrnatss as the caller and a genome)")
      inp <- if (!is.na(ctl) && ctl != "NA") unlist(yr_reads(ctl), use.names = FALSE) else NULL
      bg <- yr_background(id)
      tiers <- yr_tiers(list(cs))
      tier_col <- c(core = "steelblue", sensitive = "darkorange")[tiers]
      h <- lapply(setNames(tiers, tiers), function(t) yr_hist(cs[[t]]))
      h_in <- if (length(inp)) yr_hist(inp) else NULL
      plot(NA, xlim = range(yr_breaks), ylim = c(0, max(c(h_in, unlist(h)))), xaxs = "i",
           xlab = "reads starting on a YR initiator (%)", ylab = "fraction", main = id)
      if (length(inp)) {
        rect(head(yr_breaks, -1), 0, tail(yr_breaks, -1), h_in, col = adjustcolor("grey30", 0.35), border = NA)
      }
      for (t in tiers) lines(yr_breaks, c(h[[t]], tail(h[[t]], 1)), type = "s", col = tier_col[[t]], lwd = 2)
      if (is.finite(bg)) abline(v = 100 * bg, lty = 2, lwd = 2)
      legend("topleft", inset = 0.01, bg = "white", box.col = NA, cex = 0.85,
        legend = c(sprintf("csRNA %s: %d TSSs, median %.0f%%", tiers,
                           vapply(tiers, function(t) length(cs[[t]]), numeric(1)),
                           vapply(tiers, function(t) 100 * median(cs[[t]]), numeric(1))),
                   if (length(inp)) sprintf("input %s: %d clusters, median %.0f%%", ctl, length(inp), 100 * median(inp)),
                   if (is.finite(bg)) sprintf("background: %.0f%%", 100 * bg)),
        col = c(tier_col, if (length(inp)) NA, if (is.finite(bg)) "black"),
        fill = c(rep(NA, length(tiers)), if (length(inp)) adjustcolor("grey30", 0.35), if (is.finite(bg)) NA),
        border = NA, lwd = c(rep(2, length(tiers)), if (length(inp)) NA, if (is.finite(bg)) 2),
        lty = c(rep(1, length(tiers)), if (length(inp)) NA, if (is.finite(bg)) 2))
    })
  add_panel(id, paste0(id, "_nucleotides"), "Nucleotides around TSSs",
    "Base composition around the called TSSs (cluster centres, from the caller's frequency file).",
    function() {
      if (is.null(freq)) skip("no frequency file (needs a genome)")
      x <- as.numeric(freq[[1]])
      w <- abs(x) <= 100
      cols <- c("A frequency", "C frequency", "G frequency", "T frequency")
      if (!all(cols %in% names(freq))) skip("unexpected frequency file")
      matplot(x[w], freq[w, cols], type = "l", lty = 1, lwd = 2,
              col = c("darkgreen", "steelblue", "orange", "firebrick"),
              xlab = "position relative to TSS (bp)", ylab = "frequency", main = id)
      legend("topright", c("A", "C", "G", "T"), col = c("darkgreen", "steelblue", "orange", "firebrick"),
             lwd = 2, bty = "n", horiz = TRUE)
    })
  add_panel(id, paste0(id, "_metaplot"), "Signal at annotated TSSs",
    "Mean normalized csRNA signal around annotated TSSs (up to 20,000), sense above and antisense below; sharp sense signal at 0 and divergent antisense upstream are expected.",
    function() {
      if (is.null(gtf_tss)) skip("no GTF")
      bw_pos <- file.path(p[["bw_dir"]], paste0(id, ".rpm.pos.bw"))
      bw_neg <- file.path(p[["bw_dir"]], paste0(id, ".rpm.neg.bw"))
      if (!file.exists(bw_pos) || !file.exists(bw_neg)) skip("no bigWigs")
      pr <- profile(bw_pos, bw_neg, gtf_tss)
      ylim <- c(-max(pr$anti), max(pr$sense))
      plot(pr$x, pr$sense, type = "l", lwd = 2, col = "steelblue", ylim = ylim,
           xlab = "position relative to annotated TSS (bp)", ylab = "mean signal",
           main = sprintf("%s (%d annotated TSSs)", id, pr$n))
      lines(pr$x, -pr$anti, lwd = 2, col = "firebrick")
      abline(h = 0, v = 0, lty = 3)
      legend("topright", c("sense", "antisense"), col = c("steelblue", "firebrick"), lwd = 2, bty = "n")
    })
  add_panel(id, paste0(id, "_shape"), "TSS shape",
    "Width of the 10-90% read span and Shannon entropy of each called TSS (csrnatss's shape.txt); low values mean sharp initiation.",
    function() {
      f <- file.path(p[["tss_dir"]], paste0(id, ".shape.txt"))
      if (!file.exists(f)) skip("no shape.txt (csrnatss writes it)")
      sh <- read.delim(f, comment.char = "#", check.names = FALSE)
      if (!is.null(tss_tab)) sh <- sh[sh[[1]] %in% tss_tab[[1]], ]
      wd <- as.numeric(sh[["pct0.9"]]) - as.numeric(sh[["pct0.1"]])
      op <- par(mfrow = c(1, 2)); on.exit(par(op))
      hist(pmin(wd, 100), breaks = 50, col = "steelblue", border = NA, xlab = "10-90% span (bp, capped at 100)",
           main = sprintf("median %g bp", median(wd, na.rm = TRUE)))
      hist(as.numeric(sh$shannon), breaks = 50, col = "grey60", border = NA, xlab = "Shannon entropy",
           main = id)
    })
  dev.off()
}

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
