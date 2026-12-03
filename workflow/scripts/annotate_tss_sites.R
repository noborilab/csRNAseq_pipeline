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

# The class and nearest feature of each final TSS (tssUtils annotateTSS), as the shoot
# project's run_annotation.R made them, plus the gene of that feature. This runs before
# the TSS regions are built, since the gene and class splits (filtering /
# tss_region_split_genes, tss_region_split_classes) read it. The prepared reference is
# saved for rule annotate_tss, which annotates the regions against the same one.
#
# GeneID is the feature's gene, from the GTF's transcript-to-gene mapping, so that
# isoforms of one gene count as one gene; a feature that is not a GTF transcript (a TE
# copy from the GFF3) is its own gene, and an intergenic TSS has none.

p <- snakemake@params
promoter_dist <- as.numeric(p[["promoter_distance"]])
divergent_dist <- as.numeric(p[["divergent_distance"]])
gff3 <- p[["gff3"]]
te_pattern <- p[["te_id_pattern"]]
te_biotype <- p[["te_gene_biotype"]]

chroms <- as.character(read.table(p[["chrom_sizes"]], header = FALSE)$V1)
keep_chroms <- function(x) {
  GenomeInfoDb::keepSeqlevels(x, intersect(chroms, GenomeInfoDb::seqlevels(x)),
                              pruning.mode = "coarse")
}

TSS <- sort(keep_chroms(import(snakemake@input[["bed"]])))
stopifnot(!anyDuplicated(TSS$name))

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

tx_genes <- suppressMessages(AnnotationDbi::select(TxDb,
  keys = AnnotationDbi::keys(TxDb, keytype = "TXNAME"), columns = "GENEID", keytype = "TXNAME"))
tx_genes <- tx_genes[!is.na(tx_genes$GENEID) & !duplicated(tx_genes$TXNAME), ]
gene_of <- setNames(tx_genes$GENEID, tx_genes$TXNAME)

reference <- list(tx_data = tx_data, feature_sets = feature_sets, tx5utr = tx5utr,
                  tx_symbols = tx_symbols, te_genes = te_genes,
                  feature_coding = feature_coding)
saveRDS(reference, snakemake@output[["reference"]])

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
feature <- Anno$FeatureID
Anno$GeneID <- ifelse(is.na(feature), NA_character_,
                      ifelse(feature %in% names(gene_of), gene_of[feature], feature))
readr::write_tsv(Anno, snakemake@output[["sites"]], na = "NA")
message("Annotated ", nrow(Anno), " TSSs: ",
  paste(names(table(Anno$TSSTypeCoding)), table(Anno$TSSTypeCoding), sep = " ", collapse = ", "))
