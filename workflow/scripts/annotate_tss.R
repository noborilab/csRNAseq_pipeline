suppressWarnings(suppressMessages(suppressPackageStartupMessages({
  # The vendored tssUtils, installed by rule install_tssutils, unless
  # program/tssutils/use_installed takes it from the R library
  if (length(snakemake@input[["tssutils"]])) {
    .libPaths(c(dirname(snakemake@input[["tssutils"]]), .libPaths()))
  }
  library(tssUtils)
  library(GenomicRanges)
  library(rtracklayer)
})))

# Annotation of the final TSS set with tssUtils, as the shoot project's run_annotation.R
# did it. Each TSS's class, nearest feature and gene come from rule annotate_tss_sites
# (which runs before the TSS regions, since the gene and class splits need them), and are
# written here with the region of each TSS and the CPM of every library. The TSS regions
# are annotated the same way against the reference annotate_tss_sites prepared, each as
# one range, with the number and classes of their member TSSs; then the bidirectional
# non-coding TSS regions and their narrow inner-peak versions, and, from the shape table
# csrnatss shape wrote (rule tss_shape), the per-library Shannon entropy and Simpson
# diversity. No expression filter is applied: every final TSS is annotated, and the
# pipeline's own CPM filter has already run.

p <- snakemake@params
promoter_dist <- as.numeric(p[["promoter_distance"]])
divergent_dist <- as.numeric(p[["divergent_distance"]])
strict_width <- as.numeric(p[["bidir_strict_width"]])

chroms <- as.character(read.table(p[["chrom_sizes"]], header = FALSE)$V1)
keep_chroms <- function(x) {
  GenomeInfoDb::keepSeqlevels(x, intersect(chroms, GenomeInfoDb::seqlevels(x)),
                              pruning.mode = "coarse")
}

TSS <- sort(keep_chroms(import(snakemake@input[["bed"]])))
Quant <- as.data.frame(readr::read_tsv(snakemake@input[["cpm"]], show_col_types = FALSE))
rownames(Quant) <- Quant$TSS
Quant <- Quant[TSS$name, -1, drop = FALSE]
stopifnot(!anyNA(Quant), !anyDuplicated(TSS$name))
samples <- colnames(Quant)

ref <- readRDS(snakemake@input[["reference"]])

## TSSs ----------------------------------------------------------------------------------
Anno <- as.data.frame(readr::read_tsv(snakemake@input[["sites"]], show_col_types = FALSE,
                                      na = "NA", guess_max = 1e6))
Anno <- Anno[match(TSS$name, Anno$TSS), , drop = FALSE]
stopifnot(identical(Anno$TSS, TSS$name))
regions <- read.delim(snakemake@input[["regions"]], stringsAsFactors = FALSE)
Anno$Region <- regions$Region[match(Anno$TSS, regions$TSS)]
readr::write_tsv(cbind(Anno, Quant), snakemake@output[["anno"]])

## TSS regions ---------------------------------------------------------------------------
# Each region as one range, so a region overlapping an annotated TSS is at a promoter even
# when its strongest TSS sits a little way off; class fractions counted this way lean
# towards promoters, more so for wide regions. TopTSS and TopTSSClass give the region's
# strongest TSS (highest mean CPM across libraries) and its class, the other way to label
# a region. TSSClasses lists the classes of all its member TSSs, which disagree where a
# region joins, say, an annotated start and a nearby unannotated one.
Regions <- sort(keep_chroms(import(snakemake@input[["regions_bed"]])))
RQuant <- as.data.frame(readr::read_tsv(snakemake@input[["regions_cpm"]], show_col_types = FALSE))
rownames(RQuant) <- RQuant$Region
RQuant <- RQuant[Regions$name, -1, drop = FALSE]
RAnno <- annotateTSS(Regions, ref$tx_data,
  featureSets        = ref$feature_sets,
  tx5utr             = ref$tx5utr,
  peakAnnotations    = list(),
  geneSymbols        = ref$tx_symbols,
  teGenes            = ref$te_genes,
  featureCoding      = ref$feature_coding,
  promoterUpstream   = promoter_dist,
  promoterDownstream = promoter_dist,
  divergentDist      = divergent_dist)
colnames(RAnno)[colnames(RAnno) == "TSS"] <- "Region"
member_class <- split(Anno$TSSTypeCoding[match(regions$TSS, Anno$TSS)], regions$Region)
RAnno$NTSS <- lengths(member_class)[RAnno$Region]
RAnno$TSSClasses <- vapply(member_class[RAnno$Region],
  function(x) paste(sort(unique(x[!is.na(x)])), collapse = ","), character(1))
mean_cpm <- rowMeans(as.matrix(Quant))[regions$TSS]
top <- vapply(split(regions$TSS, regions$Region),
  function(ids) ids[which.max(mean_cpm[ids])], character(1))
RAnno$TopTSS <- unname(top[RAnno$Region])
RAnno$TopTSSClass <- Anno$TSSTypeCoding[match(RAnno$TopTSS, Anno$TSS)]
readr::write_tsv(cbind(RAnno, RQuant), snakemake@output[["regions_anno"]])
message("Annotated ", nrow(RAnno), " TSS regions: ",
  paste(names(table(RAnno$TSSTypeCoding)), table(RAnno$TSSTypeCoding), sep = " ", collapse = ", "),
  " (by strongest TSS: ",
  paste(names(table(RAnno$TopTSSClass)), table(RAnno$TopTSSClass), sep = " ", collapse = ", "),
  "); ", sum(grepl(",", RAnno$TSSClasses)), " hold TSSs of more than one class")

## Shape (from csrnatss shape) ----------------------------------------------------------
shape <- read.delim(snakemake@input[["shape"]], comment.char = "#", colClasses = "character",
                    check.names = FALSE)
shape_matrix <- function(column) {
  m <- matrix(NA_character_, length(TSS), length(samples), dimnames = list(TSS$name, samples))
  m[cbind(match(shape$name, TSS$name), match(shape$sample, samples))] <- shape[[column]]
  m
}
for (k in c("shannon", "simpson")) {
  readr::write_tsv(as.data.frame(cbind(TSS = TSS$name, shape_matrix(k))),
                   snakemake@output[[k]], na = "NA")
}
max_pos <- shape_matrix("maxPos")
storage.mode(max_pos) <- "numeric"

## Bidirectional regions ----------------------------------------------------------------
write_bed <- function(x, f) {
  if (length(x)) export.bed(x, f) else file.create(f)
}
all_tss <- rep(TRUE, length(TSS))
bd <- defineEnhancers(TSS, Anno, all_tss, divergentDist = divergent_dist)$bdGR
write_bed(bd, snakemake@output[["bidir"]])
narrow <- bidirectionalNarrow(bd, TSS, all_tss, max_pos, Quant)
write_bed(narrow, snakemake@output[["bidir_minimal"]])
write_bed(narrow[width(narrow) >= strict_width[1] & width(narrow) <= strict_width[2]],
          snakemake@output[["bidir_strict"]])
message(length(bd), " bidirectional regions, ", length(narrow), " with inner peaks")
