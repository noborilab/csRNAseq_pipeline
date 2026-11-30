/* Shared PHRED+33 calculations for quality trimming. */
#ifndef BFQQUAL_H
#define BFQQUAL_H

#include <math.h>

typedef struct {
    double error[256];
    double threshold;
    int trimQ;
} bfq_quality_t;

static inline void bfq_quality_init(bfq_quality_t *quality, const int trimQ) {
    /* Match the original plain-char arithmetic, including on signed-char builds. */
    for (int i = 0; i < 256; i++) {
        quality->error[i] = pow(10, ((double) ((char) i - 33) / (-10.0)));
    }
    quality->threshold = pow(10, (double) trimQ / (-10.0));
    quality->trimQ = trimQ;
}

static inline int bfq_quality_below(const double mean, const bfq_quality_t *quality) {
    /* Away from the cutoff, compare error probabilities directly. Near it,
     * retain the original log10 calculation: rounding can otherwise change
     * the strict PHRED comparison. This guard does not relax the cutoff. */
    if (fabs(mean - quality->threshold) <= quality->threshold * 1e-12) {
        return (log10(mean) * -10.0) < (double) quality->trimQ;
    }
    return mean > quality->threshold;
}

#endif
