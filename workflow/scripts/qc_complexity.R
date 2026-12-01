# Library complexity, from the tag directory rather than the bedGraphs.
#
# Complexity here is the number of distinct molecules a library holds, which
# without UMIs has to be approximated by distinct fragments. The unit is the
# (position, strand, length) triple HOMER already collapses each tag directory
# into, so both ends of a read define a fragment. That matters: measured on this
# panel, 5' position alone treats between a half and three quarters of the
# distinct fragments as duplicates, because an in-TSS position carries a median of
# about 3.7 distinct lengths. Two reads sharing both ends are far more likely to
# be copies of one molecule, which is the definition Picard applies to paired-end
# data.
#
# Restricted to the final TSS set, and that restriction is not cosmetic. Measured
# genome-wide, the two libraries in the panel that failed QC outright ranked first
# and second on complexity, because a library made of scattered background has more
# distinct positions than a good one. Restricted to called TSSs they fall to the
# middle and bottom. Organelle chromosomes are dropped for the same reason csFRiP
# drops them.
#
# Three numbers come out:
#
#   TSSDistinctFrag  distinct fragments observed inside the TSS set. Depends on how
#                    deeply the library was sequenced, so it is the denominator for
#                    the other two rather than a metric to compare across libraries.
#   TSSChao1         Chao1 extrapolation of the fragments the library could yield at
#                    infinite depth, from the singleton and doubleton counts. Needs
#                    no subsampling, which is why it is here: the shallowest library
#                    on the panel had 2.5M in-TSS reads, so a fixed-depth subsample
#                    would either discard 90% of a good library's data or return NA
#                    for the libraries most worth judging. Among libraries that pass
#                    the other thresholds it tracks a depth-matched count at rho = 0.88.
#   TSSSaturation    Good's coverage, 1 - singletons/reads: the estimated chance that
#                    the next read comes from a fragment already seen. This is the
#                    one to read when deciding whether more sequencing would pay.
#                    On the RNA input series it ran 0.936 at 50 ug and 0.994 at 1 ug.
#
# Neither TSSChao1 nor TSSSaturation should be used to set Status alone. Chao1 still inflates
# for background-heavy libraries, and Saturation runs at rho = 0.77 against csFRiP
# among passing libraries, so it partly restates purity. Read them beside csFRiP.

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

sample_id <- snakemake@wildcards[["sample_cs"]]
tagdir    <- trimws(snakemake@input[["tagdir"]])
organelles <- trimws(unlist(strsplit(trimws(snakemake@params[["organelle_chroms"]]), "[[:space:]]+")))
organelles <- organelles[nzchar(organelles)]

out <- data.frame(Sample = sample_id, TSSDistinctFrag = NA_integer_,
                  TSSChao1 = NA_integer_, TSSSaturation = NA_real_)

tags <- list.files(tagdir, pattern = "\\.tags\\.tsv(\\.gz)?$", full.names = TRUE)
tags <- tags[!sub("\\.tags\\.tsv(\\.gz)?$", "", basename(tags)) %in% organelles]
if (length(tags)) {
    tss <- read_bed(trimws(snakemake@input[["tss"]]))
    if (nrow(tss)) {
        # complexity.awk streams the tag files and returns only the four counts below,
        # instead of the whole library being loaded here, which made memory grow with
        # sequencing depth. A fragment counts whatever its strand.
        tss <- tss[order(tss$chr, tss$start), ]
        regions <- tempfile(fileext = ".tsv")
        write.table(data.frame(tss$chr, tss$start - 1L, tss$end), regions, sep = "\t",
                    quote = FALSE, row.names = FALSE, col.names = FALSE)
        # The tag files, plain or gzipped (gzip -dcf passes plain ones through), are
        # streamed in; bash for pipefail, so a decompression error fails the job too.
        cmd <- paste("set -o pipefail; gzip -dcf", paste(shQuote(tags), collapse = " "),
                     "| awk -f", shQuote(file.path(snakemake@scriptdir, "complexity.awk")),
                     "-v", shQuote(paste0("regions=", regions)))
        counts <- system2("bash", c("-c", shQuote(cmd)), stdout = TRUE)
        unlink(regions)
        status <- attr(counts, "status")
        if (!is.null(status) && status != 0) stop("complexity.awk failed on ", tagdir)
        counts <- as.numeric(strsplit(counts[length(counts)], "\t", fixed = TRUE)[[1]])
        F  <- counts[1]
        f1 <- counts[2]
        f2 <- counts[3]
        N  <- counts[4]
        if (F > 0) {
            chao <- F + if (f2 > 0) f1^2 / (2 * f2) else f1 * (f1 - 1) / 2
            out[["TSSDistinctFrag"]] <- as.integer(F)
            out[["TSSChao1"]]        <- round(chao)
            out[["TSSSaturation"]]   <- round(1 - f1 / N, 4)
        }
    }
}

readr::write_tsv(out, snakemake@output[[1]])
