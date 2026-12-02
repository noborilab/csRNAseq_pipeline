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
# did it: each TSS's class and nearest feature (annotateTSS), with the CPM of every
# library; the bidirectional non-coding TSS regions and their narrow inner-peak versions;
# and, from the shape table csrnatss shape wrote (rule tss_shape), the per-library
# Shannon entropy and Simpson diversity. The TSS regions are annotated the same way, each
# as one range, with the number and classes of their member TSSs. No expression filter is
# applied: every final TSS is annotated, and the pipeline's own CPM filter has already run.

p <- snakemake@params
promoter_dist <- as.numeric(p[["promoter_distance"]])
divergent_dist <- as.numeric(p[["divergent_distance"]])
strict_width <- as.numeric(p[["bidir_strict_width"]])
gff3 <- p[["gff3"]]
te_pattern <- p[["te_id_pattern"]]
te_biotype <- p[["te_gene_biotype"]]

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

## Reference -------------------------------------------------------------------------
message("Building the transcript database from ", snakemake@input[["gtf"]])
makeTxDb <- if (requireNamespace("txdbmaker", quietly = TRUE)) {
  txdbmaker::makeTxDbFromGFF
} else {
  GenomicFeatures::makeTxDbFromGFF
}
TxDb <- suppressWarnings(suppressMessages(makeTxDb(snakemake@input[["gtf"]], format = "gtf")))

feature_sets <- list()
feature_coding <- character()
tx_symbols <- NULL
te_genes <- character()
if (nzchar(gff3)) {
  Genes <- keep_chroms(import(gff3, format = "gff3", feature.type = "gene"))
  is_te <- if (nzchar(te_pattern)) grepl(te_pattern, Genes$ID) else rep(FALSE, length(Genes))
  if (any(is_te)) {
    TE <- Genes[is_te]
    TE$name <- TE$ID
    feature_sets$TE <- prepFeatureData(TE, defaultType = "transposable_element")
    feature_coding <- c(TE = "teTSS")
  }
  if (nzchar(te_biotype) && !is.null(Genes$biotype)) {
    te_genes <- Genes$ID[!is.na(Genes$biotype) & Genes$biotype == te_biotype & !is_te]
  }
  if (!is.null(Genes$Name)) {
    has_sym <- !is.na(Genes$Name) & nzchar(Genes$Name) & Genes$Name != Genes$ID
    tx_symbols <- data.frame(Gene = Genes$ID[has_sym], Symbol = Genes$Name[has_sym],
                             stringsAsFactors = FALSE)
  }
}
utr <- GenomicFeatures::fiveUTRsByTranscript(TxDb, use.names = TRUE)
tx5utr <- unlist(range(utr), use.names = TRUE)
tx5utr$name <- names(tx5utr)
tx5utr <- keep_chroms(tx5utr)

tx_data <- prepTxData(TxDb, seqnames = intersect(chroms, GenomeInfoDb::seqlevels(TxDb)))
if (nzchar(te_pattern)) tx_data <- subsetTxData(tx_data, !grepl(te_pattern, names(tx_data$feat)))
message(sprintf("Transcripts: %d | TE copies: %d | TE genes: %d | symbols: %d",
  length(tx_data$feat), if (is.null(feature_sets$TE)) 0L else length(feature_sets$TE$feat),
  length(te_genes), if (is.null(tx_symbols)) 0L else nrow(tx_symbols)))

## Annotation --------------------------------------------------------------------------
Anno <- annotateTSS(TSS, tx_data,
  featureSets        = feature_sets,
  tx5utr             = tx5utr,
  peakAnnotations    = list(),
  geneSymbols        = tx_symbols,
  teGenes            = te_genes,
  featureCoding      = feature_coding,
  promoterUpstream   = promoter_dist,
  promoterDownstream = promoter_dist,
  divergentDist      = divergent_dist)
regions <- read.delim(snakemake@input[["regions"]], stringsAsFactors = FALSE)
Anno$Region <- regions$Region[match(Anno$TSS, regions$TSS)]
readr::write_tsv(cbind(Anno, Quant), snakemake@output[["anno"]])
message("Annotated ", nrow(Anno), " TSSs: ",
  paste(names(table(Anno$TSSTypeCoding)), table(Anno$TSSTypeCoding), sep = " ", collapse = ", "))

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
RAnno <- annotateTSS(Regions, tx_data,
  featureSets        = feature_sets,
  tx5utr             = tx5utr,
  peakAnnotations    = list(),
  geneSymbols        = tx_symbols,
  teGenes            = te_genes,
  featureCoding      = feature_coding,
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
