suppressWarnings(suppressMessages(suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
})))

# Shared by qc_plots_library.R (rule qc_plots_library, one job per called csRNA library)
# and qc_plots.R (rule qc_plots, the summary panels and the page). Each panel is drawn as
# <key>.png in qc/plots and into the open PDF, and recorded in `panels`, which the library
# jobs write out (write_panels) for the page to read back (read_panels).

p <- snakemake@params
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
panel_table <- function(panels) {
  field <- function(f) vapply(panels, `[[`, "", f)
  data.frame(section = field("section"), title = field("title"), caption = field("caption"),
             png = field("png"), status = field("status"), reason = field("reason"),
             stringsAsFactors = FALSE)
}
write_panels <- function(panels, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(panel_table(panels), path, sep = "\t", quote = TRUE, row.names = FALSE)
}
read_panels <- function(path) {
  t <- read.delim(path, colClasses = "character", na.strings = character())
  lapply(seq_len(nrow(t)), function(i) as.list(t[i, ]))
}
read_tab <- function(path) {
  if (!file.exists(path) || file.size(path) == 0) return(NULL)
  read.delim(path, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
}
lib_colours <- function(n) hcl.colors(max(n, 2), "Dark 3")[seq_len(n)]

lengths_of <- function(id) {
  t <- read_tab(file.path(p[["tagdir_dir"]], id, "tagLengthDistribution.txt"))
  if (is.null(t)) return(NULL)
  data.frame(len = as.numeric(t[[1]]), frac = as.numeric(t[[2]]))
}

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
