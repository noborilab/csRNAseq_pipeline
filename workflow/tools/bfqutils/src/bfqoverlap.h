/* Shared PE overlap detection for merge and trimpe.
 *
 * This follows fastp's overlap analysis
 * (https://github.com/OpenGene/fastp/blob/master/src/overlapanalysis.cpp).
 * In that algorithm an offset is accepted exactly when the number of
 * mismatches in the first min(overlap_len, 50) bases of the overlap is within
 * the limit: mismatches further along never change the outcome. So instead of
 * a branchy base-by-base loop with an early exit, each offset counts the
 * mismatches in a fixed 64-byte window and masks off positions past that
 * length. The compiler turns this into a handful of vector instructions.
 */
#ifndef BFQOVERLAP_H
#define BFQOVERLAP_H

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BFQ_OVERLAP_COMPARE 50  /* fastp's complete_compare_require */
#define BFQ_OVERLAP_WINDOW  64  /* >= BFQ_OVERLAP_COMPARE, also the buffer padding */

/* Non-ACGT bases map to 'n' (R1) and 'N' (R2 complement) so they never match. */
static const unsigned char dnatable[256] = {
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110,  65, 110,  67, 110, 110, 110,  71, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110,  84, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110,  65, 110,  67, 110, 110, 110,  71, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110,  84, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110,
    110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110, 110
};

static const unsigned char rctable[256] = {
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 84, 78, 71, 78, 78, 78, 67, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 65, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 84, 78, 71, 78, 78, 78, 67, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 65, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78,
    78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78, 78
};


typedef struct {
    unsigned char *fwd;  /* dnatable(R1) */
    unsigned char *rc;   /* rctable(reverse(R2)): the reverse complement of R2 */
    size_t m;
} bfq_overlap_t;

static inline void bfq_overlap_init(bfq_overlap_t *ov) {
    ov->fwd = NULL;
    ov->rc = NULL;
    ov->m = 0;
}

static inline void bfq_overlap_free(bfq_overlap_t *ov) {
    free(ov->fwd);
    free(ov->rc);
    bfq_overlap_init(ov);
}

static inline int bfq_overlap_mismatches(const unsigned char *a, const unsigned char *b, const int n) {
    /* a and b must both be readable for BFQ_OVERLAP_WINDOW bytes. */
    unsigned char d = 0;
    for (int i = 0; i < BFQ_OVERLAP_WINDOW; i++) {
        d += (unsigned char) ((a[i] != b[i]) & (i < n));
    }
    return d;
}

/* Fill the normalized buffers. Each buffer keeps at least BFQ_OVERLAP_WINDOW
 * initialized bytes past the end of the sequence, so the fixed-size window
 * reads in bfq_overlap_mismatches() stay in bounds. */
static inline void bfq_overlap_prepare(bfq_overlap_t *ov,
    const char *fs, const int fl, const char *rs, const int rl) {
    const size_t need = (size_t) (fl > rl ? fl : rl) + BFQ_OVERLAP_WINDOW;
    if (need > ov->m) {
        free(ov->fwd);
        free(ov->rc);
        ov->m = need * 2;
        ov->fwd = calloc(ov->m, 1);
        ov->rc = calloc(ov->m, 1);
        if (ov->fwd == NULL || ov->rc == NULL) {
            fputs("[E::bfq_overlap_prepare] Out of memory.\n", stderr);
            exit(EXIT_FAILURE);
        }
    }
    for (int i = 0; i < fl; i++) ov->fwd[i] = dnatable[(unsigned char) fs[i]];
    for (int i = 0; i < rl; i++) ov->rc[i] = rctable[(unsigned char) rs[rl - i - 1]];
}

/* Search positive offsets (R1 starts before R2's reverse complement) first,
 * then negative ones, and report the first acceptable overlap. Call
 * bfq_overlap_prepare() first. Returns false if no overlap is found. */
static inline bool bfq_overlap_find(const bfq_overlap_t *ov, const int fl, const int rl,
    const int overlapRequire, const int diffLimit, const float diffPercentLimit,
    int *offset_out, int *overlap_len_out) {

    for (int offset = 0; offset <= fl - overlapRequire; offset++) {
        const int overlap_len = fl - offset < rl ? fl - offset : rl;
        const int pct_limit = (int) (overlap_len * diffPercentLimit);
        const int limit = diffLimit < pct_limit ? diffLimit : pct_limit;
        const int n = overlap_len < BFQ_OVERLAP_COMPARE ? overlap_len : BFQ_OVERLAP_COMPARE;
        if (bfq_overlap_mismatches(ov->fwd + offset, ov->rc, n) <= limit) {
            *offset_out = offset;
            *overlap_len_out = overlap_len;
            return true;
        }
    }

    for (int offset = 0; offset >= -(rl - overlapRequire); offset--) {
        const int overlap_len = fl < rl + offset ? fl : rl + offset;
        const int pct_limit = (int) (overlap_len * diffPercentLimit);
        const int limit = diffLimit < pct_limit ? diffLimit : pct_limit;
        const int n = overlap_len < BFQ_OVERLAP_COMPARE ? overlap_len : BFQ_OVERLAP_COMPARE;
        if (bfq_overlap_mismatches(ov->fwd, ov->rc - offset, n) <= limit) {
            *offset_out = offset;
            *overlap_len_out = overlap_len;
            return true;
        }
    }

    return false;
}

#endif
