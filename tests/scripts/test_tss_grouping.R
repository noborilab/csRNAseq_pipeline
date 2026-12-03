# Regression tests for workflow/scripts/tss_grouping.R, which tss_regions.R and the
# region-level CPM filter share.
source("workflow/scripts/tss_grouping.R")

# 150 bp windows centred on the summits
grp <- function(summit, strand = "+", chr = "chr1", gap = 200, max_width = 0, keys = list()) {
  n <- length(summit)
  group_tss(rep_len(chr, n), rep_len(strand, n), summit, summit - 74, summit + 75,
            gap, max_width, keys)
}
same <- function(x, y) stopifnot(identical(as.integer(x), as.integer(y)))

# Chaining on summits: 200 bp joins, 201 bp does not, and the chain carries on
same(grp(c(1000, 1200, 1401, 1600)), c(1, 1, 2, 2))
# Input order does not matter
same(grp(c(1600, 1000, 1401, 1200)), c(2, 1, 2, 1))
# Strands and chromosomes never join
same(grp(c(1000, 1100), strand = c("+", "-")), c(1, 2))
same(grp(c(1000, 1100), chr = c("chr1", "chr2")), c(1, 2))

# Keys: a new region where the gene changes, with a missing gene its own value
same(grp(c(1000, 1100, 1200, 1300), keys = list(c("g1", "g1", "g2", "g2"))), c(1, 1, 2, 2))
same(grp(c(1000, 1100, 1200), keys = list(c("g1", NA, NA))), c(1, 2, 2))
# Two keys: either changing starts a region
same(grp(c(1000, 1100, 1200, 1300),
         keys = list(c("g1", "g1", "g1", "g1"), c("pc", "pc", "nc", "nc"))), c(1, 1, 2, 2))

# Width cap: windows 1000-74..1700+75 span 851 bp, cut at the widest gap (between
# 1300 and 1500), leaving two pieces under 500 bp
same(grp(c(1000, 1150, 1300, 1500, 1700), max_width = 500), c(1, 1, 1, 2, 2))
# Cut again until every piece fits; of equal gaps, the one nearest the middle
same(grp(c(1000, 1100, 1200, 1300), max_width = 250), c(1, 1, 2, 2))
same(grp(c(1000, 1100, 1200, 1300), max_width = 150), c(1, 2, 3, 4))
same(grp(c(1000, 1100, 1200, 1300, 1400, 1500), max_width = 400), c(1, 1, 1, 2, 2, 2))
# A single TSS wider than the cap stays whole, and 0 never cuts
same(group_tss("chr1", "+", 1000, 500, 1500, 200, max_width = 300), 1)
same(grp(seq(1000, 5000, by = 100), max_width = 0), rep(1, 41))

# Empty input
stopifnot(identical(group_tss(character(), character(), numeric(), numeric(), numeric(), 200),
                    integer()))
# A missing summit is an error, not a silent region
stopifnot(inherits(tryCatch(grp(c(1000, NA)), error = identity), "error"))

cat("TSS grouping regressions passed\n")
