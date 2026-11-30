/*
 *   bfqutils merge: FastQ PE read merging
 *   Copyright (C) 2025  Benjamin Jean-Marie Tremblay
 *
 *   This program is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU General Public License as published by
 *   the Free Software Foundation, either version 3 of the License, or
 *   (at your option) any later version.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU General Public License for more details.
 *
 *   You should have received a copy of the GNU General Public License
 *   along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <getopt.h>
#include <locale.h>
#include <limits.h>
#include <errno.h>
#include <math.h>
#include "kseq.h"
#include "zlib.h"
#include "version.h"
#include "bfqqual.h"
#include "bfqoverlap.h"
#include "bfqout.h"
#include "bfqread.h"

#define DEFAULT_OVERLAP_REQUIRE         15
#define DEFAULT_DIFF_LIMIT               5
#define DEFAULT_DIFF_PERCENT_LIMIT     0.2
#define DEFAULT_MIN_PHRED_QUAL          15
#define DEFAULT_MAX_NON_QUALIFIED      0.4
#define DEFAULT_MAX_N_BASES              5
#define DEFAULT_POLYG_N                 10
#define DEFAULT_TRIM_QUAL               20
#define DEFAULT_TRIM_WIN                 5

#define error(do_exit, msg, ...) do { \
    fprintf(stderr, "[E::%s] " msg "\n", __func__, ##__VA_ARGS__); \
    if (do_exit) { \
      fputs("Encountered fatal error, exiting. Run bfqutils merge -h for usage.\n", stderr); \
      exit(EXIT_FAILURE); \
    } } while (0) 
#define quit(msg, ...) error(true, msg, ##__VA_ARGS__)

#define min(x, y) ((x) < (y) ? (x) : (y))
#define max(x, y) ((x) > (y) ? (x) : (y))

KSEQ_INIT(gzFile, gzread)

static inline void *calloc_or_die(size_t size, const char *func_name) {
    void *result = calloc(1, size);
    if (result == NULL) {
        fprintf(stderr, "[E::%s] Out of memory (requested %lu B).\n", func_name, size);
        exit(EXIT_FAILURE);
    }
    return result;
}
#define alloc(size) calloc_or_die((size), __func__)

static void help(void) {
    printf(
        "bfqutils v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "Usage:  bfqutils merge [options] R1.fq[.gz] R2.fq[.gz] > merged.fq\n"
        " -o <int>   Required overlap for a merge to occur. Default: %d\n"
        " -d <int>   Maximum number of mismatches between alignments. Default: %d\n"
        " -p <dbl>   Maximum fraction of mismatches between alignments. Default: %.1f\n"
        " -Q <int>   Minimum PHRED+33 quality to consider a base high quality. Default: %d\n"
        " -u <dbl>   Maximum fraction of bases allowed to be low quality. Default: %.1f\n"
        " -n <int>   Maximum number of Ns allowed. Default: %d\n"
        " -g <int>   Number of Gs to trigger polyG tail trimming. Default: %d\n"
        " -t <int>   Mean window quality threshold for trimming 3-prime bases. Default: %d.\n"
        " -w <int>   Window size of 3-prime base trimming. Default: %d\n"
        " -m <int>   Max merged read length.\n"
        " -z         Compress the output as gzip.\n"
        " -Z <int>   Gzip compression level, from 0 to 12 (implies -z). Default: %d\n"
        " -P         Don't check that R1 and R2 read names match.\n"
        " -q         Make the program quiet.\n"
        " -v         Print the version and exit.\n"
        " -h         Print this help message and exit.\n"
        , BFQUTILS_VERSION, BFQUTILS_YEAR
        , DEFAULT_OVERLAP_REQUIRE
        , DEFAULT_DIFF_LIMIT
        , DEFAULT_DIFF_PERCENT_LIMIT
        , DEFAULT_MIN_PHRED_QUAL
        , DEFAULT_MAX_NON_QUALIFIED
        , DEFAULT_MAX_N_BASES
        , DEFAULT_POLYG_N
        , DEFAULT_TRIM_QUAL
        , DEFAULT_TRIM_WIN
        , BFQ_OUT_GZ_LEVEL
    );
}

static int str_split(char *str, char **res, const char sep, const int max_size) {
  const char delim[2] = { sep, '\0' };
  int field_n = 0;
  if (strlen(str) == 0) return 0;
  res[field_n++] = strtok(str, delim);
  while (field_n < max_size && res[field_n - 1] != NULL) {
    res[field_n++] = strtok(NULL, delim);
  }
  if (field_n == max_size && res[field_n - 1] != NULL) return -1;
  return field_n - 1;
}

typedef struct {
    char *seq, *qual;
    size_t m;
} merged_t;

/* Build the merged read from R1 and the reverse complement of R2. Within the
 * overlap, each position takes the base and quality from whichever read has
 * the higher quality there. Returns the merged length. */
static inline int merge_reads(const kseq_t *fwd_kseq, const kseq_t *rev_kseq, const bfq_overlap_t *ov, merged_t *mg, const int offset, const int overlap_len) {

    const int rl = (int) rev_kseq->seq.l;
    const int from_fwd = overlap_len + max(0, offset);
    const int from_rev = offset > 0 ? rl - overlap_len : 0;
    const int len = from_fwd + from_rev;

    if ((size_t) len + 1 > mg->m) {
        while (mg->m < (size_t) len + 1) mg->m *= 2;
        free(mg->seq);
        free(mg->qual);
        mg->seq = alloc(mg->m);
        mg->qual = alloc(mg->m);
    }

    memcpy(mg->seq, fwd_kseq->seq.s, from_fwd);
    memcpy(mg->qual, fwd_kseq->qual.s, from_fwd);
    /* ov->rc already holds the reverse complement of R2. */
    memcpy(mg->seq + from_fwd, ov->rc + (rl - from_rev), from_rev);
    for (int i = 0; i < from_rev; i++) {
        mg->qual[from_fwd + i] = rev_kseq->qual.s[(from_rev - i) - 1];
    }
    mg->seq[len] = 0;
    mg->qual[len] = 0;

    const int start1 = max(0, offset);
    const int start2 = rl - max(0, -offset) - 1;
    const int start_rc = max(0, -offset);
    for (int i = 0; i < overlap_len; i++) {
        const int p1 = start1 + i;
        const int p2 = start2 - i;
        if ((unsigned char) rev_kseq->qual.s[p2] > (unsigned char) fwd_kseq->qual.s[p1]) {
            mg->qual[p1] = rev_kseq->qual.s[p2];
            mg->seq[p1] = (char) ov->rc[start_rc + i];
        }
    }

    return len;

}

/* Write " merged_<from_fwd>_<from_rev>" into buf and return its length. */
static inline int format_merged_tag(char *buf, const int from_fwd, const int from_rev) {
    int l = 0;
    const char *tag = " merged_";
    while (*tag) buf[l++] = *tag++;
    const int nums[2] = { from_fwd, from_rev };
    for (int k = 0; k < 2; k++) {
        char digits[12];
        int nd = 0;
        unsigned int v = (unsigned int) nums[k];
        do { digits[nd++] = (char) ('0' + v % 10); v /= 10; } while (v);
        while (nd) buf[l++] = digits[--nd];
        if (k == 0) buf[l++] = '_';
    }
    return l;
}

static inline int trimPolyG(kseq_t *read, const int polyG_n) {
    // https://github.com/OpenGene/fastp/blob/master/src/polyx.cpp
    const int allowOneMismatchForEach = 8;
    const int maxMismatch = 5;
    int mismatch = 0, firstGPos = (int) read->seq.l - 1;
    int i, allowedMismatch;
    for (i = 0; i < (int) read->seq.l; i++) {
        if (read->seq.s[(int) read->seq.l - i - 1] != 'G') {
            mismatch++;
        } else {
            firstGPos = (int) read->seq.l - i - 1;
        }
        allowedMismatch = (i + 1) / allowOneMismatchForEach;
        if (mismatch > maxMismatch || (mismatch > allowedMismatch && i >= polyG_n - 1)) {
            break;
        }
    }
    if (i >= polyG_n) {
       read->seq.s[firstGPos] = 0; 
       read->seq.l = firstGPos;
       read->qual.s[firstGPos] = 0; 
       read->qual.l = firstGPos;
    }
    return (int) read->seq.l;
}

static inline int trim3p(kseq_t *read, const bfq_quality_t *quality, const int trimW) {
    double avgQual = 0;
    int toTrim = -1;
    if (read->seq.l >= trimW) {
        for (int i = read->seq.l - trimW; i > -1; i--) {
            avgQual = 0;
            for (int j = i; j < i + trimW; j++) {
                avgQual += quality->error[(unsigned char) read->qual.s[j]];
            }
            avgQual /= trimW;
            if (bfq_quality_below(avgQual, quality)) {
                toTrim = i;
            } else {
                break;
            }
        }
        if (toTrim > -1) {
            read->seq.s[toTrim] = 0;
            read->qual.s[toTrim] = 0;
            read->seq.l = toTrim;
            read->qual.l = toTrim;
        }
    }
    return (int) read->seq.l;
}

static void fqmerge(const char *fwd, const char *rev, const int overlapRequire, const int diffLimit, const float diffPercentLimit, const bool quiet, const char minPhredQual, const float maxNonQualified, const int maxNBases, const int polyG_n, const int trimQ, const int trimW, const int maxLen, const bool checkNames, bfq_out_t *out) {

    int offset, overlap_len;

    gzFile fwd_f = gzopen(fwd, "r"); 
    gzFile rev_f = gzopen(rev, "r"); 
    if (fwd_f == NULL) quit("Failed to open file %s [%s]", fwd, strerror(errno));
    if (rev_f == NULL) quit("Failed to open file %s [%s]", rev, strerror(errno));

    kseq_t *fwd_kseq = kseq_init(fwd_f);
    kseq_t *rev_kseq = kseq_init(rev_f);

    merged_t mg;
    mg.m = 256;
    mg.seq = alloc(mg.m);
    mg.qual = alloc(mg.m);

    bfq_overlap_t ov;
    bfq_overlap_init(&ov);

    int64_t reads_n = 0, merged_n = 0, filtered_n = 0;

    bfq_quality_t quality;
    bfq_quality_init(&quality, trimQ);

    while (true) {
        const int fwd_ret = kseq_read(fwd_kseq);
        if (!bfq_read_ok(fwd_ret, fwd_kseq->is_fastq, fwd, reads_n + 1)) break;
        reads_n++;
        const int rev_ret = kseq_read(rev_kseq);
        if (!bfq_read_ok(rev_ret, rev_kseq->is_fastq, rev, reads_n)) {
            quit("PE FastQ files do not have the same number of reads (%s has fewer).", rev);
        }
        if (checkNames) {
            bfq_read_check_pair(fwd_kseq->name.s, fwd_kseq->name.l,
                rev_kseq->name.s, rev_kseq->name.l, fwd, rev, reads_n);
        }

        if (!trim3p(fwd_kseq, &quality, trimW)) continue;
        if (!trim3p(rev_kseq, &quality, trimW)) continue;
        if (!trimPolyG(fwd_kseq, polyG_n)) continue;
        if (!trimPolyG(rev_kseq, polyG_n)) continue;

        const int fl = (int) fwd_kseq->seq.l, rl = (int) rev_kseq->seq.l;
        bfq_overlap_prepare(&ov, fwd_kseq->seq.s, fl, rev_kseq->seq.s, rl);
        if (!bfq_overlap_find(&ov, fl, rl, overlapRequire, diffLimit, diffPercentLimit,
                &offset, &overlap_len)) {
            continue;
        }
        const int len = merge_reads(fwd_kseq, rev_kseq, &ov, &mg, offset, overlap_len);

        const int from_fwd = overlap_len + max(0, offset);
        const int from_rev = offset > 0 ? rl - overlap_len : 0;
        // https://github.com/OpenGene/fastp/blob/master/src/filter.cpp
        int lowQualNum = 0, nBaseNum = 0;
        for (int i = 0; i < len; i++) {
          if (mg.qual[i] < minPhredQual) lowQualNum++;
          if (mg.seq[i] == 'N') nBaseNum++;
        }
        if ((lowQualNum > (int) (maxNonQualified * (float) len)) ||
            (nBaseNum > maxNBases) || (len < overlapRequire) ||
            (maxLen > 0 && len > maxLen)) {
            filtered_n++;
        } else {
            char tag[32];
            const int tag_l = format_merged_tag(tag, from_fwd, from_rev);
            bfq_out_fastq(out, fwd_kseq->name.s, fwd_kseq->name.l,
                fwd_kseq->comment.s, fwd_kseq->comment.l, tag, tag_l,
                mg.seq, len, mg.qual, len);
        }
        merged_n++;
    }

    {
        const int rev_ret = kseq_read(rev_kseq);
        if (bfq_read_ok(rev_ret, rev_kseq->is_fastq, rev, reads_n + 1)) {
            quit("PE FastQ files do not have the same number of reads (%s has more).", rev);
        }
    }

    kseq_destroy(fwd_kseq);
    kseq_destroy(rev_kseq);
    free(mg.seq);
    free(mg.qual);
    bfq_overlap_free(&ov);

    gzclose(fwd_f);
    gzclose(rev_f);

    if (!quiet) {
        fprintf(stderr, "Processed %'lld read pairs\n", reads_n);
        fprintf(stderr, "Created %'lld merged reads (%.2f%%)\n",
            merged_n, reads_n > 0 ? 100 * (double) merged_n / (double) reads_n : 0.0);
        fprintf(stderr, "Output %'lld filtered reads (%.2f%%)\n",
            merged_n - filtered_n, reads_n > 0 ? 100 * (double) (merged_n - filtered_n) / (double) reads_n : 0.0);
    }

}

int main_merge(int argc, char *argv[]) {

    setlocale(LC_NUMERIC, "en_US.UTF-8");  // For thousandths sep

    int overlapRequire = DEFAULT_OVERLAP_REQUIRE;
    int diffLimit = DEFAULT_DIFF_LIMIT;
    float diffPercentLimit = DEFAULT_DIFF_PERCENT_LIMIT;
    int minPhredQual = DEFAULT_MIN_PHRED_QUAL + 33;
    float maxNonQualified = DEFAULT_MAX_NON_QUALIFIED; 
    int maxNBases = DEFAULT_MAX_N_BASES; 
    int polyG_n = DEFAULT_POLYG_N;
    int trimQ = DEFAULT_TRIM_QUAL;
    int trimW = DEFAULT_TRIM_WIN;
    int maxLen = 0;
    int gzLevel = BFQ_OUT_GZ_LEVEL;
    bool gzip = false, quiet = false, checkNames = true;

    int opt;
    while ((opt = getopt(argc, argv, "o:d:p:Q:u:n:g:t:w:m:zZ:Pqvh")) != -1) {
        switch (opt) {
            case 'o':
                overlapRequire = atoi(optarg);
                if (overlapRequire < 1) quit("Error: -o must be a positive integer");
                break;
            case 'd':
                diffLimit = atoi(optarg);
                if (diffLimit < 0) quit("Error: -d must be greater or equal to 0");
                break;
            case 'p':
                diffPercentLimit = atof(optarg);
                if (diffPercentLimit < 0.0f || diffPercentLimit > 1.0f) {
                    quit("Error: -p must be between 0 and 1");
                }
                break;
            case 'Q':
                minPhredQual = atoi(optarg);
                if (minPhredQual > 127 - 33) {
                    minPhredQual = 127 - 33;
                }
                if (minPhredQual < 0) {
                    minPhredQual = 0;
                }
                minPhredQual += 33;
                break;
            case 'u':
                maxNonQualified = atof(optarg);
                if (maxNonQualified < 0.0f || maxNonQualified > 1.0f) {
                    quit("Error: -u must be between 0 and 1");
                }
                break;
            case 'n':
                maxNBases = atoi(optarg);
                if (maxNBases < 0) {
                    quit("Error: -n must be greater or equal to 0");
                }
                break;
            case 'g':
                polyG_n = atoi(optarg);
                if (polyG_n < 0) {
                    quit("Error: -g must be greater or equal to 0");
                }
                break;
            case 't':
                trimQ = atoi(optarg);
                if (trimQ > 127 - 33) {
                    trimQ = 127 - 33;
                }
                if (trimQ < 0) {
                    trimQ = 0;
                }
                break;
            case 'w':
                trimW = atoi(optarg);
                if (trimW < 1) {
                    quit("Error: -w must be a positive integer");
                }
                break;
            case 'm':
                maxLen = atoi(optarg);
                if (maxLen < 1) {
                    quit("Error: -m must be a positive integer");
                }
                break;
            case 'z':
                gzip = true;
                break;
            case 'Z':
                gzLevel = atoi(optarg);
                if (gzLevel < 0 || gzLevel > 12) quit("Error: -Z must be between 0 and 12");
                gzip = true;
                break;
            case 'P':
                checkNames = false;
                break;
            case 'q':
                quiet = true;
                break;
            case 'v':
                printf("bfqutils v%s\n", BFQUTILS_VERSION);
                exit(EXIT_SUCCESS);
            case 'h':
                help();
                exit(EXIT_SUCCESS);
            default:
                fputs("Encountered fatal error, exiting. Run bfqutils merge -h for usage.\n", stderr);
                exit(EXIT_FAILURE);
        }
    }

    const int n_files = argc - optind;
    if (!n_files) quit("Missing input files.");

    if (n_files != 2) {
        quit("Expected two input files, found %d.\n", n_files);
    }

    char *fwd_f[1024];
    char *rev_f[1024];
    const int n_fwd = str_split(argv[optind], fwd_f, ',', 1024);
    const int n_rev = str_split(argv[optind + 1], rev_f, ',', 1024);

    if (n_fwd < 0 || n_rev < 0) quit("Too many input files (the maximum is 1023).");
    if (n_fwd == 0 || n_rev == 0) quit("Missing input files.");
    if (n_fwd != n_rev) {
        fprintf(stderr, "Error: found %d R1 files and %d R2 files.\n", n_fwd, n_rev);
        exit(EXIT_FAILURE);
    }

    bfq_out_t *out = bfq_out_open(stdout, gzip, gzLevel);

    for (int i = 0; i < n_fwd; i++) {
        fqmerge(fwd_f[i], rev_f[i], overlapRequire, diffLimit, diffPercentLimit, quiet, (char) minPhredQual, maxNonQualified, maxNBases, polyG_n, trimQ, trimW, maxLen, checkNames, out);
    }

    bfq_out_close(out);

    return EXIT_SUCCESS;

}

