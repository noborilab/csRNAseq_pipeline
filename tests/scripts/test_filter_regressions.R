# Exercise the production scripts without requiring a workflow engine.
suppressPackageStartupMessages(library(rtracklayer))
setClass("FilterTest", slots = c(input = "list", output = "list", params = "list",
                                 scriptdir = "character"))
tmp <- tempfile("filter-regressions-")
dir.create(tmp)
fixtures <- "tests/data/unit_fixtures"
run_script <- function(name, input, output, params) {
    env <- new.env(parent = globalenv())
    env$snakemake <- new("FilterTest", input = input, output = output, params = params,
                         scriptdir = "workflow/scripts")
    sys.source(paste0("workflow/scripts/", name, ".R"), envir = env)
}
must_fail <- function(expr, pattern) {
    error <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
cons_params <- list(ids = "condA_csrna1 condA_csrna2 condB_csrna1",
    sample_names = "condA condA condB", sample_types = "csrna csrna csrna",
    replicates = "1 2 1", min_reps = 2L, exclude_failed = FALSE, merge = "union", merge_distance = 25L,
    bed_dir = paste0(fixtures, "/per_sample_tss"), chrom_sizes = "tests/data/chrom.sizes",
    mirnas = "", trnas = "")
cons_input <- list(qc_cs = paste0(fixtures, "/qc_initial_cs.txt"))
cons_output <- list(bed = file.path(tmp, "consensus.bed"), summits = file.path(tmp, "summits.txt"))
run_consensus <- function() run_script("collect_consensus_tss", cons_input, cons_output, cons_params)
run_consensus()
bed <- import(cons_output[[1]])
# The condB-only locus at 7000 must not enter a two-replicate consensus.
stopifnot(length(bed) == 6L, !any(start(bed) == 7001L))
# Merging on summits instead, the two condA calls over 5000-5200 have summits 100 bp apart,
# so neither initiation site has two replicates.
cons_params$merge <- "summit"
run_consensus()
bed <- import(cons_output[[1]])
stopifnot(length(bed) == 5L, !any(start(bed) == 7001L), !any(start(bed) <= 5200L & end(bed) > 5000L))
cons_params$merge <- "union"
# Tiers: a group of sensitive calls only needs tss_sensitive_min_reps (2) libraries of one
# sample. Marking the calls at 1075 (all three libraries) and 7100 (condB's alone) as
# sensitive keeps the first, which condA has twice, and drops the second.
saved <- cons_params
tierdir <- file.path(tmp, "tiers"); dir.create(tierdir)
file.copy(list.files(cons_params$bed_dir, full.names = TRUE), tierdir)
for (f in list.files(tierdir, "summits", full.names = TRUE)) {
    x <- read.delim(f, header = FALSE)
    x$V4 <- ifelse(x$V2 %in% c(1075, 7100), "sensitive", "core")
    write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
cons_params <- modifyList(cons_params, list(bed_dir = tierdir, merge = "summit", min_reps = 1L,
                                            sensitive_min_reps = 2L))
run_consensus()
bed <- import(cons_output[[1]])
minus <- as.character(strand(bed)) == "-"
stopifnot(length(bed) == 7L, !any(minus & start(bed) <= 7200L & end(bed) > 7000L),
          any(start(bed) <= 1075L & end(bed) >= 1075L))
cons_params$sensitive_min_reps <- 1L
run_consensus()
stopifnot(length(import(cons_output[[1]])) == 8L)
cons_params <- saved
qc <- read.delim(cons_input$qc_cs)
qc$Status[qc$Sample == "condA_csrna2"] <- "FAIL"
cons_input$qc_cs <- file.path(tmp, "qc.txt")
write.table(qc, cons_input$qc_cs, sep = "\t", row.names = FALSE, quote = FALSE)
cons_params$exclude_failed <- TRUE
must_fail(run_consensus(), "no TSSs meet tss_min_reps")
cons_params$min_reps <- 1L
run_consensus()
stopifnot(length(import(cons_output[[1]])) == 6L)

cs <- read.delim(paste0(fixtures, "/tss.consensus.raw.txt"), check.names = FALSE)
inp <- read.delim(paste0(fixtures, "/tss.consensus.in.raw.txt"), check.names = FALSE)
cscols <- grep(" Tag Count", names(cs))
incols <- grep(" Tag Count", names(inp))
cs[, cscols] <- 10
inp[, incols] <- 10
cs[1, cscols] <- 40; inp[1, incols] <- 2   # normalized ratio 2: retained
cs[2, cscols] <- 20; inp[2, incols] <- 4   # normalized ratio 0.5: removed
cs[3, cscols] <- 5; inp[3, incols] <- 0    # floor: ratio 0.5 (1 after rescaling), removed
depth_cs <- read.delim(paste0(fixtures, "/stats_cs.txt"))
depth_in <- read.delim(paste0(fixtures, "/stats_in.txt"))
depth_cs$TotalReads <- 1100; depth_cs$OrganelleReads <- 100
depth_in$TotalReads <- 120; depth_in$OrganelleReads <- 20
inputs <- list(quant = file.path(tmp, "cs.txt"), quant_in = file.path(tmp, "in.txt"),
    stats_cs = file.path(tmp, "depth_cs.txt"), stats_in = file.path(tmp, "depth_in.txt"),
    bed = paste0(fixtures, "/tss.consensus.bed"),
    sizes = paste0(fixtures, "/tss.consensus.sizes.txt"))
outputs <- list(bed = file.path(tmp, "final.bed"), raw = file.path(tmp, "raw.txt"),
    norm = file.path(tmp, "cpm.txt"), normfactors = file.path(tmp, "factors.txt"))
params <- list(min_cpm = 0, min_samples = 1, srna_sizes = "", max_srna_fraction = 0.5,
    srna_min_reads = 100, srna_min_samples = 1, top_sizes_n = 2,
    max_top_sizes_fraction = 1, min_cs_in_ratio = 1.5, min_ratio_samples = 2,
    cs_ids = "condA_csrna1 condA_csrna2 condB_csrna1",
    paired_in_ids = "condA_input1 condA_input2 condA_input1")
save_tables <- function() {
    for (entry in list(list(cs, inputs$quant), list(inp, inputs$quant_in),
                      list(depth_cs, inputs$stats_cs), list(depth_in, inputs$stats_in)))
        write.table(entry[[1]], entry[[2]], sep = "\t", row.names = FALSE, quote = FALSE)
}
run_normalize <- function() run_script("normalize_tss_quantification", inputs, outputs, params)
save_tables(); run_normalize()
stopifnot(identical(read.delim(outputs$raw)$TSS, "TSS_1"))
# Shuffled input rows are safe; doubling input depth and its nonzero counts must
# preserve the enriched locus. The one-read floor means exact scale invariance
# is not expected at zero input. Shared input pairing is exercised by condB.
inp <- inp[nrow(inp):1, ]
inp[, incols] <- inp[, incols] * 2
depth_in$TotalReads <- 220
save_tables(); run_normalize()
stopifnot(identical(read.delim(outputs$raw)$TSS, "TSS_1"))
inp[1, 3] <- inp[1, 3] + 1
save_tables(); must_fail(run_normalize(), "coordinates/strands disagree")
inp[1, 3] <- inp[1, 3] - 1
good_inp <- inp
inp <- inp[-1, ]
save_tables(); must_fail(run_normalize(), "same unique consensus TSS IDs")
inp <- good_inp
# A missing/non-positive denominator is not silently treated as an enriched locus.
depth_in$TotalReads <- depth_in$OrganelleReads
save_tables(); must_fail(run_normalize(), "positive finite non-organelle library depths")
depth_in$TotalReads <- 220
# A single csRNA library must preserve its column name/dimensions.
cs <- cs[, c(seq_len(cscols[1] - 1L), cscols[1]), drop = FALSE]
params$cs_ids <- "condA_csrna1"
params$paired_in_ids <- "condA_input1"
params$min_ratio_samples <- 1
save_tables(); run_normalize()
stopifnot(identical(read.delim(outputs$raw)$TSS, "TSS_1"))
# Disabled ratio filter does not read stale/missing ratio inputs.
params$min_cs_in_ratio <- 0
run_normalize()
stopifnot(nrow(read.delim(outputs$raw)) == 10L)

# A skip_calling library is normalised alongside the called ones but must not change
# anything about them. condC is built to matter if it were allowed to: it is the only
# library with reads at TSS_7, so it would carry that cluster through the CPM filter,
# and its square-root count total is the largest, so it would become the TMM reference.
cs <- read.delim(paste0(fixtures, "/tss.consensus.raw.txt"), check.names = FALSE)
cscols <- grep(" Tag Count", names(cs))
params <- modifyList(params, list(min_cpm = 1, min_samples = 1, min_cs_in_ratio = 0,
    cs_ids = "condA_csrna1 condA_csrna2 condB_csrna1",
    paired_in_ids = "condA_input1 condA_input2 condA_input1",
    called_ids = "condA_csrna1 condA_csrna2 condB_csrna1"))
save_tables(); run_normalize()
without <- lapply(outputs[c("raw", "norm", "normfactors")], read.delim)
stopifnot(!"TSS_7" %in% without$raw$TSS)
cs[["condC_csrna1 Tag Count (4 of 4)"]] <- ifelse(cs[[1]] == "TSS_7", 1000L, 500L)
params$cs_ids <- "condA_csrna1 condA_csrna2 condB_csrna1 condC_csrna1"
params$paired_in_ids <- "condA_input1 condA_input2 condA_input1 NA"
save_tables(); run_normalize()
with_skip <- lapply(outputs[c("raw", "norm", "normfactors")], read.delim)
called <- c("condA_csrna1", "condA_csrna2", "condB_csrna1")
stopifnot(identical(with_skip$raw$TSS, without$raw$TSS),
          identical(with_skip$raw[called], without$raw[called]),
          identical(with_skip$norm[called], without$norm[called]),
          identical(with_skip$normfactors[with_skip$normfactors$sample %in% called, ],
                    without$normfactors))
skip_factor <- with_skip$normfactors$norm.factors[with_skip$normfactors$sample == "condC_csrna1"]
stopifnot(length(skip_factor) == 1L, is.finite(skip_factor), skip_factor > 0,
          "condC_csrna1" %in% names(with_skip$norm))
# tss_cpm_level: a weak initiation site whose summit is 150 bp from a strong one fails the
# CPM filter on its own but stays with its region; an equally weak lone site goes either
# way.
inputs$bed <- file.path(tmp, "regions.bed")
writeLines(c("testchr1\t999\t1100\tTSS_1\t0\t+", "testchr1\t1149\t1250\tTSS_2\t0\t+",
             "testchr1\t5999\t6100\tTSS_3\t0\t+"), inputs$bed)
inputs$summits <- file.path(tmp, "summits.txt")
writeLines(c("TSS\tSummit", "TSS_1\t1050", "TSS_2\t1200", "TSS_3\t6050"), inputs$summits)
cs <- data.frame(PeakID = paste0("TSS_", 1:3), Chr = "testchr1", Start = c(1000, 1150, 6000),
                 End = c(1100, 1250, 6100), Strand = "+", Annotation = NA, check.names = FALSE)
cs[["condA_csrna1 Tag Count (1 of 1)"]] <- c(999990, 5, 5)
params <- modifyList(params, list(min_cpm = 10, min_samples = 1, min_cs_in_ratio = 0,
    cs_ids = "condA_csrna1", paired_in_ids = "condA_input1", called_ids = "condA_csrna1",
    cpm_level = "site", region_distance = 250L, region_max_width = 750L))
save_tables(); run_normalize()
stopifnot(identical(read.delim(outputs$raw)$TSS, "TSS_1"))
params$cpm_level <- "region"
run_normalize()
stopifnot(identical(read.delim(outputs$raw)$TSS, c("TSS_1", "TSS_2")))
# The width cap applies to the filter's regions too: at most 200 bp, the two sites are
# judged apart again
params$region_max_width <- 200L
run_normalize()
stopifnot(identical(read.delim(outputs$raw)$TSS, "TSS_1"))
unlink(tmp, recursive = TRUE)
cat("Filter regression tests passed\n")
