suppressWarnings(suppressMessages(suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
})))

# TSS regions: the final TSSs, which are single initiation sites, grouped as
# tss_grouping.R describes. TSSs on one strand chain while their summits lie within
# filtering/tss_region_summit_distance bp, with annotation a new region starts where the
# gene or the TSS's location (promoter, intragenic, intergenic) changes, and a region wider
# than filtering/tss_region_max_width is
# cut at its widest summit gap until it fits. A broad promoter with several initiation
# sites becomes one region. Each region spans its TSSs' windows (so regions cut from one
# chain can overlap a little), and its counts are the sums of its TSSs' raw counts and
# CPMs; the CPMs are TMMwsp-normalized and so add up as they are.

source(file.path(snakemake@scriptdir, "tss_grouping.R"))
p <- snakemake@params
tss <- import(snakemake@input[["bed"]])
summits <- read.delim(snakemake@input[["summits"]], stringsAsFactors = FALSE)
summit <- summits$Summit[match(tss$name, summits$TSS)]

keys <- list()
splits <- character()
if (length(snakemake@input[["sites"]])) {
  sites <- read.delim(snakemake@input[["sites"]], stringsAsFactors = FALSE, na.strings = "NA")
  i <- match(tss$name, sites$TSS)
  if (anyNA(i)) stop("the TSS annotation does not cover every final TSS; rerun annotate_tss_sites")
  if (isTRUE(p[["split_genes"]])) {
    keys$gene <- sites$GeneID[i]
    splits <- c(splits, "gene")
  }
  if (isTRUE(p[["split_classes"]])) {
    # Location rather than pcTSS/ncTSS: tssUtils calls a sense TSS just downstream of an
    # annotated TSS (outside any 5' UTR) ncTSS, which would cut one promoter in two
    keys$class <- sites$TSSTypeLocation[i]
    splits <- c(splits, "class")
  }
}

distance <- as.integer(p[["distance"]])
max_width <- as.integer(p[["max_width"]])
id <- group_tss(seqnames(tss), strand(tss), summit, start(tss), end(tss),
                gap = distance, max_width = max_width, keys = keys)

members <- split(seq_along(tss), id)
first <- vapply(members, `[`, integer(1), 1L)
regions <- GRanges(seqnames(tss)[first],
                   IRanges(vapply(members, function(m) min(start(tss)[m]), numeric(1)),
                           vapply(members, function(m) max(end(tss)[m]), numeric(1))),
                   strand = strand(tss)[first])
o <- order(as.character(seqnames(regions)), start(regions), as.character(strand(regions)))
regions <- regions[o]
members <- members[o]
regions$name <- paste0("REG_", seq_along(regions))
n <- lengths(members)
regions$score <- n
# Members in genome order within each region
members <- lapply(members, function(m) m[order(start(tss)[m])])
members <- data.frame(TSS = tss$name[unlist(members)],
                      Region = rep(regions$name, n), stringsAsFactors = FALSE)
export.bed(regions, snakemake@output[["bed"]])
readr::write_tsv(members, snakemake@output[["members"]])

sum_by_region <- function(path, out) {
  q <- as.data.frame(readr::read_tsv(path, show_col_types = FALSE))
  m <- as.matrix(q[match(members$TSS, q$TSS), -1, drop = FALSE])
  s <- rowsum(m, members$Region, reorder = FALSE)
  readr::write_tsv(as.data.frame(cbind(Region = rownames(s), s)), out)
}
sum_by_region(snakemake@input[["raw"]], snakemake@output[["raw"]])
sum_by_region(snakemake@input[["cpm"]], snakemake@output[["cpm"]])
cat("Grouped ", length(tss), " TSSs with summits within ", distance, " bp",
    if (max_width > 0) paste0(", at most ", max_width, " bp wide") else "",
    if (length(splits)) paste0(", split by ", paste(splits, collapse = " and ")) else "",
    " into ", length(regions), " regions (", sum(n > 1), " with more than one TSS, widest ",
    max(width(regions)), " bp)\n", sep = "")
