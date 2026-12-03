# QC plots for one called csRNA library (rule qc_plots_library): its panels as PNGs in
# qc/plots and in <library>.pdf, and the list of them for the page that rule qc_plots
# writes. Panels whose data the run does not have (no GTF, no genome FASTA, merging by
# union) say so instead of failing.

source(file.path(snakemake@scriptdir, "qc_plots_common.R"))
out_dir <- dirname(snakemake@output[["pdf"]])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
id <- snakemake@wildcards[["sample"]]
ctl <- controls[[id]]
qc <- read_tab(snakemake@input[["qc"]])
len_tabs <- setNames(lapply(c(id, ctl), function(i) if (is.na(i) || i == "NA") NULL else lengths_of(i)),
                     c(id, ctl))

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

pdf(snakemake@output[["pdf"]], width = 10, height = 7)
{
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

write_panels(panels, snakemake@output[["panels"]])
cat("Drew ", length(panels), " QC panels for ", id, "\n", sep = "")
