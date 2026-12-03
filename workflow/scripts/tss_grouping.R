# How TSSs are grouped into TSS regions, shared by tss_regions.R (tss.regions.*) and
# normalize_tss_quantification.R (the region-level CPM filter), so that the two agree.
#
# TSSs on one strand are taken in summit order, and a new region starts where the next
# summit lies more than `gap` bp from the previous one, or where any of `keys` (the TSS's
# gene, its class) differs from the previous TSS's (a missing key counts as a value of
# its own). A region wider than `max_width`, measured from its first window start to its
# last window end, is then cut at its widest summit gap (on a tie, the one nearest the
# middle of the region), and so is each piece, until every piece fits or holds a single
# TSS. A `max_width` of 0 leaves regions uncut.
#
# Chaining on summits rather than window edges makes `gap` mean the same thing for every
# TSS, however broad its calls were. Cutting at the widest gap keeps tight clusters of
# initiation sites together and breaks where the TSSs are sparsest; it does not look at
# expression, so the same genome gives the same regions in any project with the same TSSs.
#
# Returns one integer per TSS, in input order: the TSS's region.

group_tss <- function(chr, strand, summit, start, end, gap, max_width = 0, keys = list()) {
  n <- length(summit)
  if (!n) return(integer())
  if (anyNA(summit)) stop("every TSS needs a summit to be grouped into regions")
  o <- order(as.character(chr), as.character(strand), summit, method = "radix")
  chr <- as.character(chr)[o]
  strand <- as.character(strand)[o]
  s <- summit[o]
  st <- start[o]
  en <- end[o]
  brk <- c(TRUE, chr[-1] != chr[-n] | strand[-1] != strand[-n] | diff(s) > gap)
  for (k in keys) {
    k <- as.character(k)[o]
    k[is.na(k)] <- ""
    brk <- brk | c(TRUE, k[-1] != k[-n])
  }
  if (max_width > 0) {
    # Each cut is one more region start, at the TSS just after the widest gap
    cuts <- function(i) {
      if (length(i) < 2L || max(en[i]) - min(st[i]) + 1 <= max_width) return(integer())
      g <- diff(s[i])
      tied <- which(g == max(g))
      # Of equally wide gaps, the one nearest the middle of the region's span
      mid <- (min(st[i]) + max(en[i])) / 2
      j <- tied[which.min(abs((s[i][tied] + s[i][tied + 1L]) / 2 - mid))]
      c(cuts(i[seq_len(j)]), i[j + 1L], cuts(i[(j + 1L):length(i)]))
    }
    pieces <- split(seq_len(n), cumsum(brk))
    wide <- vapply(pieces, function(i) max(en[i]) - min(st[i]) + 1 > max_width, logical(1))
    for (i in pieces[wide]) brk[cuts(i)] <- TRUE
  }
  out <- integer(n)
  out[o] <- cumsum(brk)
  out
}
