# 5'-end precision at annotated small-RNA gene classes.
#
# csRNA-seq should place its reads on capped 5' ends. Two annotation classes make
# that testable inside a single library, with no matched input and no
# normalisation, because each is scored as a ratio against its own neighbourhood:
#
#   snRNA  Sm-class spliceosomal snRNAs are Pol II transcripts and are capped, so
#          a working library puts nearly all of their signal on the annotated 5'
#          end. Measured across an enzyme panel this ran 94% with alkaline
#          phosphatase present and 72% without.
#   tRNA   RNase P leaves a 5'-monophosphate exactly at the mature 5' end. That
#          end is ligation-competent the moment the phosphatase step fails, so
#          tRNA precision moves the opposite way, 48% to 62% in the same panel.
#
# snRNA5pPct is the one to watch. Measured across the enzyme panel it splits
# cleanly: every library with the phosphatase scored 92.4 or better and every
# library without it 88.9 or worse, a gap of 4.5 SD. tRNA5pPct does not separate
# on its own (30.3 to 65.9 with the phosphatase present) because it only moves in
# the most extreme arm, so it is reported as a mechanistic cross-check rather
# than a threshold. Do NOT combine them into a ratio or a difference: the tRNA noise
# swamps the snRNA signal and destroys the clean split (tested, both fail).
#
# Reads are taken from the raw bedGraphs, whose coordinates are the 5' base of
# each read, so no re-counting is needed.

WINDOW <- 500L   # neighbourhood that counts as "at this gene"
ONEND  <- 5L     # distance that counts as "on the 5' end"

# Everything below is base R. rtracklayer and GenomicRanges did the same with
# import() and distanceToNearest(), but loading them took about 800 MB, against a few
# tens of MB for the bedGraph itself. Distances follow IRanges: max(gap - 1, 0) between
# two ranges, so identical and adjacent positions are both 0.

# Leading track, browser and comment lines, which a bedGraph or BED may start with.
n_header <- function(path) {
    head <- readLines(path, n = 50L, warn = FALSE)
    n <- 0L
    for (l in head) {
        if (grepl("^(#|track|browser)", l) || !nzchar(l)) n <- n + 1L else break
    }
    n
}

# A bedGraph as 1-based closed intervals with their scores, on one strand.
read_bg <- function(path, strand) {
    if (!nchar(path) || !file.exists(path)) return(NULL)
    bg <- tryCatch(read.table(path, sep = "\t", header = FALSE, quote = "",
                              comment.char = "", skip = n_header(path),
                              colClasses = c("character", "numeric", "numeric", "numeric")),
                   error = function(e) NULL)
    if (is.null(bg) || !nrow(bg)) return(NULL)
    data.frame(chr = bg[[1]], start = bg[[2]] + 1, end = bg[[3]], score = bg[[4]],
               strand = strand, stringsAsFactors = FALSE)
}

# Annotated features as their 5' base: the start on + and unstranded features, the end
# on -, as resize(fix = "start") gives them.
read_five <- function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines) & !grepl("^(#|track|browser)", lines)]
    if (!length(lines)) return(NULL)
    b <- read.table(text = lines, sep = "\t", quote = "", comment.char = "",
                    colClasses = "character", fill = TRUE)
    strand <- if (ncol(b) >= 6) b[[6]] else rep("*", nrow(b))
    strand[!strand %in% c("+", "-")] <- "*"
    data.frame(chr = b[[1]], strand = strand,
               pos = ifelse(strand == "-", as.numeric(b[[3]]), as.numeric(b[[2]]) + 1),
               stringsAsFactors = FALSE)
}

f_sn <- trimws(snakemake@params[["snrnas"]])
f_tr <- trimws(snakemake@params[["trnas"]])
sample_id <- snakemake@wildcards[["sample_cs"]]

out <- data.frame(Sample = sample_id, snRNA5pPct = NA_real_, tRNA5pPct = NA_real_)

if (nchar(f_sn) || nchar(f_tr)) {
    reads <- rbind(read_bg(trimws(snakemake@input[["bg_p"]]), "+"),
                   read_bg(trimws(snakemake@input[["bg_n"]]), "-"))

    # Each read's distance to the nearest feature 5' end on its own strand (unstranded
    # features match either), so antisense signal cannot inflate the ratio. Reads with
    # no such feature on their chromosome take no part, as distanceToNearest() leaves
    # them out.
    precision <- function(path) {
        if (!nchar(path) || !file.exists(path) || is.null(reads) || !nrow(reads)) return(NA_real_)
        five <- read_five(path)
        if (is.null(five) || !nrow(five)) return(NA_real_)
        # a BED without strand would make "5' end" meaningless
        if (all(five$strand == "*")) {
            warning("no strand in ", path, "; 5'-end precision not computed")
            return(NA_real_)
        }
        dist <- rep(NA_real_, nrow(reads))
        for (key in unique(paste(reads$chr, reads$strand))) {
            i <- which(paste(reads$chr, reads$strand) == key)
            ch <- reads$chr[i[1]]; st <- reads$strand[i[1]]
            q <- sort(five$pos[five$chr == ch & (five$strand == st | five$strand == "*")])
            if (!length(q)) next
            s <- reads$start[i]; e <- reads$end[i]
            # Nearest end at or before e, and nearest after it.
            k <- findInterval(e, q)
            before <- ifelse(k > 0, ifelse(q[pmax(k, 1)] >= s, 0, s - q[pmax(k, 1)] - 1), Inf)
            after  <- ifelse(k < length(q), q[pmin(k + 1, length(q))] - e - 1, Inf)
            dist[i] <- pmax(pmin(before, after), 0)
        }
        has <- !is.na(dist)
        if (!any(has)) return(NA_real_)
        w <- reads$score[has]; dist <- dist[has]
        near <- dist <= WINDOW
        if (!any(near) || sum(w[near]) == 0) return(NA_real_)
        100 * sum(w[near & dist <= ONEND]) / sum(w[near])
    }

    out[["snRNA5pPct"]] <- precision(f_sn)
    out[["tRNA5pPct"]]  <- precision(f_tr)
}

readr::write_tsv(out, snakemake@output[[1]])
