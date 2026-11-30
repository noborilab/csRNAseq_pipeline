# Read with base R rather than rtracklayer, which on its own took most of this job's
# memory (about 800 MB) to parse one BED file. Start becomes 1-based, as import() gave it.
read_bed <- function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines) & !grepl("^(#|track|browser)", lines)]
    if (!length(lines)) {
        return(data.frame(chr = character(), start = integer(), end = integer(),
                          name = character(), strand = character()))
    }
    b <- read.table(text = lines, sep = "\t", quote = "", comment.char = "",
                    colClasses = "character")
    data.frame(chr = b[[1]], start = as.integer(b[[2]]) + 1L, end = as.integer(b[[3]]),
               name = if (ncol(b) >= 4) b[[4]] else rep(NA_character_, nrow(b)),
               strand = if (ncol(b) >= 6) b[[6]] else rep("*", nrow(b)),
               stringsAsFactors = FALSE)
}

# Read-size composition of every consensus TSS cluster, for ONE csRNA library.
# merge_size_composition.R joins the per-library files into tss.consensus.sizes.txt.
#
# HOMER tag directories store the aligned length of each read next to its 5' position, so
# the size distribution of the reads initiating in a cluster can be measured directly. Two
# things are counted here:
#
#   reads        total reads whose 5' end falls in the cluster
#   srna         of those, how many fall in filtering.tss_srna_sizes
#   top1..topN   of those, how many fall in the cluster's 1..N commonest read lengths
#
# Why the second one: abundant uncapped small RNAs (in plants the 21-25 nt siRNAs, above
# all the 24 nt Pol IV class over transposons) survive the enzymatic depletion well enough
# to be called as TSS clusters, and enrichment over the input library stops rejecting them
# once the csRNA library degrades, because a library that has lost its capped signal is
# proportionally richer in siRNA than its own input. Read size gives them away either way.
# The top-n form needs no list of suspect lengths, so it also catches species outside the
# usual small RNA sizes.
#
# top1..topN are all precomputed so that retuning filtering.tss_top_sizes_n costs nothing:
# only changing filtering.tss_srna_sizes or tss_top_sizes_max forces a re-read of the tag
# directories, which is the whole cost of this rule. Keeping the full per-cluster length
# histogram instead would serve any n exactly, but it runs to tens of millions of rows on a
# plant-sized dataset (about 2.8M per library over 113k clusters) against a handful of
# columns here, so the cumulative sums are kept instead.
#
# Clusters never overlap within a strand (collect_consensus_tss.R resolves every overlap
# before writing tss.consensus.bed), so a read's 5' position identifies its cluster
# unambiguously and findInterval() is exact.

TAG_COLS <- c("name", "chr", "pos", "strand", "count", "len")
TAG_TYPES <- "cciidi"

split_param <- function(x) {
    x <- trimws(as.character(x))
    if (!nzchar(x)) return(character(0))
    strsplit(x, "[[:space:]]+", perl = TRUE)[[1]]
}

srna_sizes <- suppressWarnings(as.integer(split_param(snakemake@params[["srna_sizes"]])))
srna_sizes <- sort(unique(srna_sizes[!is.na(srna_sizes)]))

top_max <- suppressWarnings(as.integer(snakemake@params[["top_sizes_max"]]))
if (is.na(top_max) || top_max < 1L) top_max <- 5L
max_top_frac <- suppressWarnings(as.numeric(snakemake@params[["max_top_sizes_fraction"]]))
if (is.na(max_top_frac)) max_top_frac <- 1
want_top <- max_top_frac < 1

tss <- read_bed(snakemake@input[["bed"]])
tss_names <- tss$name
n_tss <- length(tss_names)

# Both filters off: write the cluster list only and leave the tag directory alone, since
# reading it is the whole cost of this rule.
if (!length(srna_sizes) && !want_top) {
    cat("no size filter configured: no tag directory read\n")
    readr::write_tsv(data.frame(TSS = tss_names), snakemake@output[[1]])
    quit(save = "no", status = 0)
}

tagdir <- as.character(snakemake@input[["td"]])
if (length(srna_sizes)) {
    cat("Small-RNA size classes: ", paste(srna_sizes, collapse = ", "), " nt\n", sep = "")
}
if (want_top) cat("Precomputing the top 1..", top_max, " read-length shares\n", sep = "")

# size_composition.awk streams the tag files and returns one line of sums per cluster,
# holding only the current cluster's length histogram, where reading each chromosome's
# tags into memory here made memory follow the largest chromosome.
regions <- tempfile(fileext = ".tsv")
sums <- tempfile(fileext = ".tsv")
ord <- order(tss$chr, tss$strand, tss$start)
write.table(data.frame(ord, tss$chr[ord], ifelse(tss$strand[ord] == "-", 1L, 0L),
                       tss$start[ord] - 1L, tss$end[ord]),
            regions, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
files <- list.files(tagdir, pattern = "\\.tags\\.tsv(\\.gz)?$", full.names = TRUE)
files <- files[file.size(files) > 0]
if (!length(files)) files <- "/dev/null"
# The tag files, plain or gzipped (gzip -dcf passes plain ones through), are streamed in;
# bash for pipefail, so a decompression error fails the job too.
cmd <- paste("set -o pipefail; gzip -dcf", paste(shQuote(files), collapse = " "),
             "| awk -f", shQuote(file.path(snakemake@scriptdir, "size_composition.awk")),
             "-v", shQuote(paste0("regions=", regions)),
             "-v", shQuote(paste0("srna=", paste(srna_sizes, collapse = " "))),
             "-v", shQuote(paste0("top_max=", if (want_top) top_max else 0L)))
status <- system2("bash", c("-c", shQuote(cmd)), stdout = sums)
if (status != 0) stop("size_composition.awk failed on ", tagdir)

reads <- numeric(n_tss)
srna  <- numeric(n_tss)
tops  <- matrix(0, nrow = n_tss, ncol = top_max,
                dimnames = list(NULL, paste0("top", seq_len(top_max))))
if (file.size(sums) > 0) {
    s <- as.matrix(read.table(sums, sep = "\t", colClasses = "numeric"))
    reads[s[, 1]] <- s[, 2]
    srna[s[, 1]]  <- s[, 3]
    if (want_top) tops[s[, 1], ] <- s[, 3 + seq_len(top_max), drop = FALSE]
}
unlink(c(regions, sums))

out <- data.frame(TSS = tss_names, reads = reads, stringsAsFactors = FALSE)
if (length(srna_sizes)) out[["srna"]] <- srna

if (want_top) out <- cbind(out, as.data.frame(tops))

readr::write_tsv(out, snakemake@output[[1]])
cat("  ", basename(tagdir), ": ", format(sum(reads), big.mark = ","),
    " reads in clusters\n", sep = "")
