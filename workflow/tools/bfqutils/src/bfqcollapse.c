/*
 *   bfqutils: Ben's FastQ Utilities
 *   Copyright (C) 2026  Benjamin Jean-Marie Tremblay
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

/* Collapse identical read sequences into one FASTA record each, named <n>_x<count>.
 *
 * Small RNA libraries repeat the same sequences many times over, and an aligner that
 * ignores base qualities (bwa, for one) places identical sequences identically, so
 * aligning each sequence once and carrying its count in the name gives the same result
 * for a fraction of the work, as long as whatever reads the alignments adds the counts
 * back.
 *
 * The sequences are held in a hash table whose memory is capped (-m). When the cap is
 * reached, the sequences counted so far are written out and counting starts afresh, so
 * a sequence can then appear in more than one record; the counts still add up to the
 * number of reads, only the collapsing is less complete. Records come out in the order
 * their sequences were first seen (within each such round), which makes the output
 * deterministic.
 *
 * Storage: each distinct sequence is appended to an arena as a 4-byte count, a 4-byte
 * length and the sequence bytes, and the table holds arena offsets (plus one, so that
 * zero marks an empty slot), with linear probing. Writing out is then a walk along the
 * arena, in insertion order.
 */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include "kseq.h"
#include "zlib.h"
#include "version.h"
#include "bfqout.h"

#define error(do_exit, msg, ...) do { \
    fprintf(stderr, "[E::%s] " msg "\n", __func__, ##__VA_ARGS__); \
    if (do_exit) { \
      fputs("Encountered fatal error, exiting. Run bfqutils collapse -h for usage.\n", stderr); \
      exit(EXIT_FAILURE); \
    } } while (0)
#define quit(msg, ...) error(true, msg, ##__VA_ARGS__)

#define DEFAULT_MEM_MB 4096
#define MIN_TABLE_SLOTS ((size_t) 1 << 16)
#define REC_HEADER 8   /* uint32 count, uint32 length */

KSEQ_INIT(gzFile, gzread)

static void help(void) {
    printf(
        "bfqutils v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
        "Usage:  bfqutils collapse [options] reads.fq[.gz]\n"
        "Collapse identical read sequences into one FASTA record each, named\n"
        "<n>_x<count>, where <count> is the number of reads with that sequence.\n"
        "Records come out in the order their sequences were first seen.\n"
        " -m <int>   Memory for the sequence table, in MB [%d]. When it is full,\n"
        "            the sequences counted so far are written out and counting\n"
        "            starts again, so a sequence may then appear more than once;\n"
        "            the counts still add up to the number of reads.\n"
        " -z         Gzip the output.\n"
        " -Z <int>   Gzip the output at this level, 0 to 12 [%d].\n"
        " -o <file>  Write the read and record counts here instead of stderr.\n"
        " -N         Do not write the read and record counts.\n"
        " -v         Print the version and exit.\n"
        " -h         Print this message and exit.\n"
        "Use - to read from stdin. FastQ and FASTA input are both accepted, and\n"
        "base qualities are dropped.\n"
        , BFQUTILS_VERSION, BFQUTILS_YEAR, DEFAULT_MEM_MB, BFQ_OUT_GZ_LEVEL
    );
}

typedef struct {
    char *arena;
    size_t used, cap;       /* bytes */
    uint64_t *slots;        /* arena offset + 1, or 0 when empty */
    size_t n_slots, n;      /* table size (a power of two) and sequences held */
    size_t limit;           /* bytes for arena and table together */
} table_t;

static void *xmalloc(size_t size) {
    void *p = malloc(size);
    if (p == NULL) quit("Out of memory (%zu bytes)", size);
    return p;
}

/* 64-bit hash of the sequence, eight bytes at a time. */
static inline uint64_t hash_seq(const char *s, const size_t l) {
    uint64_t h = 0x9E3779B97F4A7C15ULL ^ (uint64_t) l;
    size_t i = 0;
    for (; i + 8 <= l; i += 8) {
        uint64_t k;
        memcpy(&k, s + i, 8);
        k *= 0xBF58476D1CE4E5B9ULL;
        k ^= k >> 31;
        h = (h ^ k) * 0x94D049BB133111EBULL;
    }
    uint64_t k = 0;
    for (size_t j = 0; i < l; i++, j += 8) k |= (uint64_t) (unsigned char) s[i] << j;
    h = (h ^ k) * 0x94D049BB133111EBULL;
    h ^= h >> 29;
    h *= 0xBF58476D1CE4E5B9ULL;
    h ^= h >> 32;
    return h;
}

static inline uint32_t rec_count(const table_t *t, const size_t off) {
    uint32_t c;
    memcpy(&c, t->arena + off, 4);
    return c;
}

static inline uint32_t rec_len(const table_t *t, const size_t off) {
    uint32_t l;
    memcpy(&l, t->arena + off + 4, 4);
    return l;
}

static void table_init(table_t *t, const size_t limit) {
    t->limit = limit;
    t->n_slots = MIN_TABLE_SLOTS;
    t->slots = calloc(t->n_slots, sizeof(uint64_t));
    if (t->slots == NULL) quit("Out of memory");
    t->cap = (size_t) 1 << 20;
    t->arena = xmalloc(t->cap);
    t->used = 0;
    t->n = 0;
}

static void table_free(table_t *t) {
    free(t->arena);
    free(t->slots);
}

static void table_rehash(table_t *t, const size_t n_slots) {
    uint64_t *slots = calloc(n_slots, sizeof(uint64_t));
    if (slots == NULL) quit("Out of memory");
    const size_t mask = n_slots - 1;
    for (size_t off = 0; off < t->used; off += REC_HEADER + rec_len(t, off)) {
        size_t i = hash_seq(t->arena + off + REC_HEADER, rec_len(t, off)) & mask;
        while (slots[i]) i = (i + 1) & mask;
        slots[i] = off + 1;
    }
    free(t->slots);
    t->slots = slots;
    t->n_slots = n_slots;
}

/* Bytes the table would hold after adding a sequence of length l. */
static inline size_t bytes_after(const table_t *t, const size_t l) {
    size_t slots = t->n_slots;
    if ((t->n + 1) * 10 > slots * 7) slots *= 2;
    return t->used + REC_HEADER + l + slots * sizeof(uint64_t);
}

static void write_records(table_t *t, bfq_out_t *out, uint64_t *next_id, uint64_t *records) {
    char name[64];
    for (size_t off = 0; off < t->used; ) {
        const uint32_t c = rec_count(t, off), l = rec_len(t, off);
        const int nl = snprintf(name, sizeof(name), "%llu_x%u",
            (unsigned long long) ++*next_id, (unsigned) c);
        bfq_out_fasta(out, name, (size_t) nl, t->arena + off + REC_HEADER, l);
        off += REC_HEADER + l;
    }
    *records += t->n;
    t->used = 0;
    t->n = 0;
    memset(t->slots, 0, t->n_slots * sizeof(uint64_t));
}

/* Count one read; returns false when the table has no room for it. */
static bool table_add(table_t *t, const char *s, const size_t l) {
    const uint64_t h = hash_seq(s, l);
    size_t mask = t->n_slots - 1, i = h & mask;
    while (t->slots[i]) {
        const size_t off = t->slots[i] - 1;
        if (rec_len(t, off) == l && memcmp(t->arena + off + REC_HEADER, s, l) == 0) {
            uint32_t c = rec_count(t, off);
            if (c == UINT32_MAX) quit("More than %u copies of one sequence", (unsigned) UINT32_MAX);
            c++;
            memcpy(t->arena + off, &c, 4);
            return true;
        }
        i = (i + 1) & mask;
    }
    if (t->n && bytes_after(t, l) > t->limit) return false;
    if ((t->n + 1) * 10 > t->n_slots * 7) {
        table_rehash(t, t->n_slots * 2);
        mask = t->n_slots - 1;
        i = h & mask;
        while (t->slots[i]) i = (i + 1) & mask;
    }
    const size_t need = t->used + REC_HEADER + l;
    if (need > t->cap) {
        size_t cap = t->cap * 2;
        while (cap < need) cap *= 2;
        /* Grow no further than the memory cap leaves room for, but always enough */
        const size_t room = t->limit > t->n_slots * sizeof(uint64_t)
            ? t->limit - t->n_slots * sizeof(uint64_t) : need;
        if (cap > room) cap = room > need ? room : need;
        char *a = realloc(t->arena, cap);
        if (a == NULL) quit("Out of memory (%zu bytes)", cap);
        t->arena = a;
        t->cap = cap;
    }
    const uint32_t one = 1, l32 = (uint32_t) l;
    memcpy(t->arena + t->used, &one, 4);
    memcpy(t->arena + t->used + 4, &l32, 4);
    memcpy(t->arena + t->used + REC_HEADER, s, l);
    t->slots[i] = t->used + 1;
    t->used = need;
    t->n++;
    return true;
}

int main_collapse(int argc, char *argv[]) {
    bool gz = false, quiet = false;
    int gzLevel = BFQ_OUT_GZ_LEVEL;
    long mem_mb = DEFAULT_MEM_MB;
    FILE *summary = NULL;
    char *end = NULL;

    int opt;
    while ((opt = getopt(argc, argv, "m:zZ:o:Nvh")) != -1) {
        switch (opt) {
            case 'm':
                errno = 0;
                mem_mb = strtol(optarg, &end, 10);
                if (errno || end == optarg || *end != '\0' || mem_mb < 1)
                    quit("Error: -m must be a positive integer (MB)");
                break;
            case 'z':
                gz = true;
                break;
            case 'Z':
                gzLevel = atoi(optarg);
                if (gzLevel < 0 || gzLevel > 12) quit("Error: -Z must be between 0 and 12");
                gz = true;
                break;
            case 'o':
                summary = fopen(optarg, "w");
                if (summary == NULL) quit("Error: Failed to create output file %s [%s]", optarg, strerror(errno));
                break;
            case 'N':
                quiet = true;
                break;
            case 'v':
                printf("bfqutils v%s\n", BFQUTILS_VERSION);
                exit(EXIT_SUCCESS);
            case 'h':
                help();
                exit(EXIT_SUCCESS);
            default:
                fputs("Encountered fatal error, exiting. Run bfqutils collapse -h for usage.\n", stderr);
                exit(EXIT_FAILURE);
        }
    }

    const int n_files = argc - optind;
    if (!n_files) quit("Missing input file.");
    if (n_files != 1) quit("Expected one input file, found %d.", n_files);
    gzFile input;
    const char *in_name = argv[optind];
    if (in_name[0] == '-' && in_name[1] == '\0') {
        input = gzdopen(fileno(stdin), "r");
        in_name = "stdin";
    } else {
        input = gzopen(in_name, "r");
    }
    if (input == NULL) quit("Failed to open file %s [%s]", in_name, strerror(errno));

    table_t t;
    table_init(&t, (size_t) mem_mb * 1024 * 1024);
    bfq_out_t *out = bfq_out_open(stdout, gz, gzLevel);
    kseq_t *seq = kseq_init(input);

    uint64_t reads = 0, records = 0, next_id = 0, rounds = 0;
    int ret, fastq = -1;
    while ((ret = kseq_read(seq)) >= 0) {
        /* FASTA input is fine, but a FastQ file cut off in the middle of a sequence
         * line ends in what kseq reads as a FASTA record */
        if (fastq < 0) fastq = seq->is_fastq;
        else if (fastq && !seq->is_fastq) {
            quit("Record %llu in %s has no quality string: the file appears to be"
                 " truncated.", (unsigned long long) reads + 1, in_name);
        }
        reads++;
        if (!table_add(&t, seq->seq.s, seq->seq.l)) {
            write_records(&t, out, &next_id, &records);
            rounds++;
            table_add(&t, seq->seq.s, seq->seq.l);
        }
    }
    if (ret == -2) {
        quit("Malformed or truncated record %llu in %s: the quality string is missing or"
             " has a different length than the sequence.", (unsigned long long) reads + 1, in_name);
    } else if (ret < -1) {
        quit("Failed to read record %llu in %s: the file appears to be truncated or corrupt.",
             (unsigned long long) reads + 1, in_name);
    }
    write_records(&t, out, &next_id, &records);
    bfq_out_close(out);
    kseq_destroy(seq);
    gzclose(input);
    table_free(&t);

    if (!quiet) {
        FILE *s = summary ? summary : stderr;
        fprintf(s, "Reads\t%llu\nRecords\t%llu\nFlushes\t%llu\n",
            (unsigned long long) reads, (unsigned long long) records,
            (unsigned long long) rounds);
    }
    if (summary && fclose(summary) != 0) quit("Failed to write the counts [%s]", strerror(errno));
    return EXIT_SUCCESS;
}
