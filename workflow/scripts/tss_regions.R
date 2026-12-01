suppressWarnings(suppressMessages(suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
})))

# TSS regions: the final TSSs, which are single initiation sites, grouped wherever TSSs on
# one strand lie within filtering/tss_region_gap bp of each other (regions that touch or
# overlap always join). A broad promoter with several initiation sites becomes one region.
# Each region's counts are the sums of its TSSs' raw counts and CPMs; the CPMs are
# TMMwsp-normalized and so add up as they are.

gap <- as.integer(snakemake@params[["gap"]])
tss <- import(snakemake@input[["bed"]])
regions <- reduce(tss, min.gapwidth = gap + 1L, with.revmap = TRUE)
regions <- regions[order(as.character(seqnames(regions)), start(regions), as.character(strand(regions)))]
regions$name <- paste0("REG_", seq_along(regions))
n <- lengths(regions$revmap)
regions$score <- n
members <- data.frame(TSS = tss$name[unlist(regions$revmap)],
                      Region = rep(regions$name, n), stringsAsFactors = FALSE)
regions$revmap <- NULL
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
cat("Grouped ", length(tss), " TSSs within ", gap, " bp into ", length(regions), " regions (",
    sum(n > 1), " with more than one TSS)\n", sep = "")
