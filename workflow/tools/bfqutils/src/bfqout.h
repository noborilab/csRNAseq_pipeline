/* Buffered FastQ output, optionally gzip compressed with libdeflate.
 *
 * Records are assembled in a staging buffer. When the buffer fills, it is
 * either written as-is or compressed into a single gzip member. A stream of
 * concatenated gzip members is a valid gzip file (gunzip, zcat, zlib and
 * friends read them all), and since deflate only looks back 32 KB anyway,
 * the size cost of restarting every chunk is negligible.
 */
#ifndef BFQOUT_H
#define BFQOUT_H

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include "libdeflate.h"

#define BFQ_OUT_CHUNK (256 * 1024)
#define BFQ_OUT_GZ_LEVEL 6   /* default; libdeflate accepts 0 to 12 */

typedef struct {
    FILE *fp;
    struct libdeflate_compressor *compressor;  /* NULL for plain output */
    char *buf;
    size_t l, m;
    char *zbuf;
    size_t zm;
    bool wrote;  /* at least one gzip member written */
} bfq_out_t;

static void bfq_out_die(const char *what) {
    fprintf(stderr, "[E::bfq_out] %s [%s]\n", what, strerror(errno));
    fputs("Encountered fatal error, exiting.\n", stderr);
    exit(EXIT_FAILURE);
}

static inline void *bfq_out_alloc(size_t size) {
    void *p = malloc(size);
    if (p == NULL) bfq_out_die("Out of memory");
    return p;
}

/* level is the gzip compression level, ignored unless gzip is true. */
static bfq_out_t *bfq_out_open(FILE *fp, const bool gzip, const int level) {
    bfq_out_t *o = bfq_out_alloc(sizeof(bfq_out_t));
    o->fp = fp;
    o->l = 0;
    o->m = BFQ_OUT_CHUNK;
    o->buf = bfq_out_alloc(o->m);
    o->compressor = NULL;
    o->zbuf = NULL;
    o->zm = 0;
    o->wrote = false;
    if (gzip) {
        o->compressor = libdeflate_alloc_compressor(level);
        if (o->compressor == NULL) bfq_out_die("Failed to allocate gzip compressor");
        o->zm = libdeflate_gzip_compress_bound(o->compressor, o->m);
        o->zbuf = bfq_out_alloc(o->zm);
    }
    return o;
}

static void bfq_out_flush(bfq_out_t *o) {
    if (!o->l) return;
    o->wrote = true;
    if (o->compressor) {
        const size_t zl = libdeflate_gzip_compress(o->compressor, o->buf, o->l, o->zbuf, o->zm);
        if (!zl) bfq_out_die("gzip compression failed");
        if (fwrite(o->zbuf, 1, zl, o->fp) != zl) bfq_out_die("Failed to write output");
    } else {
        if (fwrite(o->buf, 1, o->l, o->fp) != o->l) bfq_out_die("Failed to write output");
    }
    o->l = 0;
}

/* Make room for n more bytes. A record larger than the buffer grows it. */
static inline void bfq_out_reserve(bfq_out_t *o, const size_t n) {
    if (o->l + n <= o->m) return;
    bfq_out_flush(o);
    if (n <= o->m) return;
    while (o->m < n) o->m *= 2;
    free(o->buf);
    o->buf = bfq_out_alloc(o->m);
    if (o->compressor) {
        free(o->zbuf);
        o->zm = libdeflate_gzip_compress_bound(o->compressor, o->m);
        o->zbuf = bfq_out_alloc(o->zm);
    }
}

static inline char *bfq_out_put(char *p, const char *s, const size_t n) {
    if (n) memcpy(p, s, n);  /* s may be NULL when n is 0, e.g. no comment */
    return p + n;
}

/* Write "@name comment[extra]\nseq\n+\nqual\n". The space after the name is
 * always written, even with an empty comment, to match earlier output. */
static inline void bfq_out_fastq(bfq_out_t *o,
    const char *name, const size_t name_l,
    const char *comment, const size_t comment_l,
    const char *extra, const size_t extra_l,
    const char *seq, const size_t seq_l,
    const char *qual, const size_t qual_l) {
    const size_t n = name_l + comment_l + extra_l + seq_l + qual_l + 7;
    bfq_out_reserve(o, n);
    char *p = o->buf + o->l;
    *p++ = '@';
    p = bfq_out_put(p, name, name_l);
    *p++ = ' ';
    p = bfq_out_put(p, comment, comment_l);
    p = bfq_out_put(p, extra, extra_l);
    *p++ = '\n';
    p = bfq_out_put(p, seq, seq_l);
    *p++ = '\n';
    *p++ = '+';
    *p++ = '\n';
    p = bfq_out_put(p, qual, qual_l);
    *p++ = '\n';
    o->l += n;
}

/* Write ">name\nseq\n". */
static inline void bfq_out_fasta(bfq_out_t *o,
    const char *name, const size_t name_l,
    const char *seq, const size_t seq_l) {
    const size_t n = name_l + seq_l + 3;
    bfq_out_reserve(o, n);
    char *p = o->buf + o->l;
    *p++ = '>';
    p = bfq_out_put(p, name, name_l);
    *p++ = '\n';
    p = bfq_out_put(p, seq, seq_l);
    *p++ = '\n';
    o->l += n;
}

/* Flush and free. The FILE is flushed but not closed. */
static void bfq_out_close(bfq_out_t *o) {
    if (o == NULL) return;
    bfq_out_flush(o);
    if (o->compressor && !o->wrote) {
        /* Like gzclose, leave a valid (empty) gzip file behind. */
        const size_t zl = libdeflate_gzip_compress(o->compressor, o->buf, 0, o->zbuf, o->zm);
        if (!zl || fwrite(o->zbuf, 1, zl, o->fp) != zl) bfq_out_die("Failed to write output");
    }
    if (fflush(o->fp) != 0) bfq_out_die("Failed to write output");
    if (o->compressor) libdeflate_free_compressor(o->compressor);
    free(o->buf);
    free(o->zbuf);
    free(o);
}

#endif
