/* Shared input checks: kseq_read() return values and R1/R2 name pairing. */
#ifndef BFQREAD_H
#define BFQREAD_H

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void bfq_read_die(void) {
    fputs("Encountered fatal error, exiting.\n", stderr);
    exit(EXIT_FAILURE);
}

/* Check the result of kseq_read(). Returns true if a FastQ record was read
 * and false at a clean end of file; anything else is fatal. Without this a
 * truncated or corrupt file would look like a normal (if short) one.
 * record_n is the 1-based number of the record that was being read. */
static inline bool bfq_read_ok(const int ret, const int is_fastq, const char *file, const int64_t record_n) {
    if (ret == -1) return false;
    if (ret == -2) {
        fprintf(stderr, "[E::bfq_read_ok] Malformed or truncated record %lld in %s:"
            " the quality string is missing or has a different length than the sequence.\n",
            (long long) record_n, file);
        bfq_read_die();
    }
    if (ret < 0) {
        fprintf(stderr, "[E::bfq_read_ok] Failed to read record %lld in %s:"
            " the file appears to be truncated or corrupt.\n", (long long) record_n, file);
        bfq_read_die();
    }
    if (!is_fastq) {
        /* kseq also returns FASTA records, which is what a FastQ file cut off
         * in the middle of a sequence line looks like. */
        fprintf(stderr, "[E::bfq_read_ok] Record %lld in %s has no quality string"
            " (FASTA input, or a truncated file).\n", (long long) record_n, file);
        bfq_read_die();
    }
    return true;
}

/* Name length with a trailing "/1" or "/2" mate suffix removed. */
static inline size_t bfq_read_base_len(const char *name, size_t l) {
    if (l >= 2 && name[l - 2] == '/' && (name[l - 1] == '1' || name[l - 1] == '2')) l -= 2;
    return l;
}

/* Quit unless R1 and R2 have the same name (ignoring any /1 and /2 suffixes).
 * kseq stops the name at the first whitespace, so Illumina's " 1:N:0:..."
 * comments are not part of the comparison. */
static inline void bfq_read_check_pair(const char *n1, const size_t l1, const char *n2, const size_t l2,
    const char *f1, const char *f2, const int64_t record_n) {
    const size_t b1 = bfq_read_base_len(n1, l1), b2 = bfq_read_base_len(n2, l2);
    if (b1 == b2 && memcmp(n1, n2, b1) == 0) return;
    fprintf(stderr, "[E::bfq_read_check_pair] Read pair %lld has mismatched names:"
        " '%s' in %s and '%s' in %s. The files may be out of sync"
        " (use -P to skip this check).\n", (long long) record_n, n1, f1, n2, f2);
    bfq_read_die();
}

#endif
