suppressWarnings(suppressMessages(suppressPackageStartupMessages(library(rtracklayer))))

# Raw-count bigWigs of one library, both strands, for a genome browser: the 5' end counts
# of the raw bedGraphs, unnormalized and unmasked, on the chromosomes in chrom_sizes. The
# minus strand is written as negative counts, like the normalized bigWigs.

cs <- read.table(snakemake@params[["cs"]], header = FALSE)
cs <- structure(cs$V2, names = as.character(cs$V1))

write_bw <- function(bg_file, bw_file, sign) {
    bg <- suppressWarnings(import(bg_file))
    bg <- bg[as.character(seqnames(bg)) %in% names(cs)]
    seqlevels(bg, pruning.mode = "coarse") <- intersect(seqlevels(bg), names(cs))
    mcols(bg)[["score"]] <- sign * abs(mcols(bg)[["score"]])
    seqlevels(bg) <- names(cs)
    seqlengths(bg) <- cs
    export.bw(bg, bw_file)
}

write_bw(snakemake@input[["bg_p"]], snakemake@output[["bw_p"]], 1)
write_bw(snakemake@input[["bg_n"]], snakemake@output[["bw_n"]], -1)
