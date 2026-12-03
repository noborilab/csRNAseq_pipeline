/*
 *   bam2td: HOMER tag directory creator from BAM/SAM/CRAM via htslib.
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

// Coordinate-sorted SAM/BAM/CRAM import with HOMER alignment semantics.
// Buffer and sort tags per chromosome, then collapse identical
// (position, strand, terminal-block length) records. Each paired alignment
// contributes 0.5; unpaired alignments contribute 1. No TLEN pair collapsing.

#include <dirent.h>
#include <errno.h>
#include <unistd.h>
#include <limits.h>
#include <math.h>
#include <inttypes.h>
#include <libgen.h>
#include <locale.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "version.h"

#define DEFAULT_MAPQ          10
#define DEFAULT_MIN_LEN        0
#define DEFAULT_MAX_LEN  INT_MAX
#define DEFAULT_TBP            0   // 0 disables the cap
#define DEFAULT_PRECISION      1
#define DEFAULT_MIS           -1   // -1 disables MD filtering
#define DEFAULT_THREADS        1
#define DEFAULT_FRAGLEN      150

// Diagnostics ---------------------------------------------------------------

#define quit(...) do {                                       \
    fprintf(stderr, "[E::%s] ", __func__);                   \
    fprintf(stderr, __VA_ARGS__);                            \
    fputc('\n', stderr);                                     \
    exit(EXIT_FAILURE);                                      \
  } while (0)

#define warn(...) do {                                       \
    fprintf(stderr, "[W::%s] ", __func__);                   \
    fprintf(stderr, __VA_ARGS__);                            \
    fputc('\n', stderr);                                     \
  } while (0)

#define msg(...) do {                                        \
    if (opts->v) fprintf(stderr, __VA_ARGS__);               \
  } while (0)

static void *alloc(size_t size) {
  void *p = calloc(1, size);
  if (p == NULL) quit("Out of memory (requested %zu B).", size);
  return p;
}

static long get_mem(void) {
  struct rusage r;
  getrusage(RUSAGE_SELF, &r);
  long bytes = r.ru_maxrss;
#ifdef __linux__
  bytes *= 1024;                  // ru_maxrss is KB on linux, bytes on macOS
#endif
  return bytes;
}

static void print_mem(FILE *out) {
  fprintf(out, "Peak memory usage: %'.2f MB\n",
          ((double) get_mem() / 1024.0) / 1024.0);
}

static void print_time(FILE *out, time_t s) {
  if (s > 7200) {
    fprintf(out, "%'.2f hours.\n", ((double) s / 60.0) / 60.0);
  } else if (s > 120) {
    fprintf(out, "%'.2f minutes.\n", (double) s / 60.0);
  } else {
    fprintf(out, "%'ld second%s.\n", s, s == 1 ? "" : "s");
  }
}

// Options -------------------------------------------------------------------

typedef enum { MODE_UNIQUE, MODE_KEEPONE, MODE_KEEPALL } import_mode_t;

typedef struct opts_t {
  const char *input;
  const char *output_dir;
  const char *genome;
  const char *name;
  double mapq;
  double tbp;
  int min_len;
  int max_len;
  int precision;
  int mis;
  int threads;
  int fraglen;
  int read_filter;               // 0 = both, 1 = not R2, 2 = R2
  import_mode_t mode;
  bool fraglen_set;
  bool pe_length;
  bool flip;
  bool single_file;
  bool sspe;
  bool omit_sn;
  bool collapsed;
  bool v;
} opts_t;

static opts_t default_opts(void) {
  opts_t o = {0};
  o.mapq = DEFAULT_MAPQ;
  o.min_len = DEFAULT_MIN_LEN;
  o.max_len = DEFAULT_MAX_LEN;
  o.tbp = DEFAULT_TBP;
  o.precision = DEFAULT_PRECISION;
  o.mis = DEFAULT_MIS;
  o.threads = DEFAULT_THREADS;
  o.fraglen = DEFAULT_FRAGLEN;
  o.mode = MODE_UNIQUE;
  return o;
}

static void usage(FILE *out) {
  fprintf(out,
"bam2td " BAM2TD_VERSION " - HOMER-style SAM/BAM/CRAM import\n"
"\nUsage: bam2td <output-dir> <input.bam|sam|cram> [options]\n"
"\nHOMER import options:\n"
"  -genome <name>       genome label in tagInfo.txt\n"
"  -name <name>         experiment name in tagInfo.txt\n"
"  -format sam|bam|cram alignment input (htslib detects the encoding)\n"
"  -unique             exclude secondary alignments, apply MAPQ (default)\n"
"  -mapq <number>      minimum MAPQ for -unique (default 10); negative: AS/XS/X0\n"
"  -keepOne / -keep    exclude secondary alignments; no MAPQ filter\n"
"  -keepAll            keep all mapped alignments; no MAPQ filter\n"
"  -read1 / -read2     retain non-R2 or R2 alignments, respectively\n"
"  -flip               flip strand before selecting the tag end\n"
"  -sspe               additionally flip R2 to match R1\n"
"  -rmsoft             use aligned ends (also the default in current HOMER)\n"
"  -omitSN             exclude alignments containing S or N in the CIGAR\n"
"  -minlen <int>       minimum input read length (default 0)\n"
"  -maxlen <int>       maximum input read length (default unlimited)\n"
"  -mis <int>          maximum letters in MD:Z (including deleted bases)\n"
"  -tbp <number>       cap weight per (position,strand,length); 0 = no cap\n"
"  -precision <1|2|3>  decimal places in tag records (default 1)\n"
"  -fragLength <n|given|pe>  metadata length, or use absolute TLEN for tag length\n"
"  -len <n|given|pe>    alias for -fragLength\n"
"  -single             write one genome.tags.tsv rather than per-chromosome files\n"
"\nAdditional bam2td options (not HOMER options):\n"
"  -p <int>            htslib decoder threads (default 1)\n"
"  -collapsed          read names end in _x<count>, the number of identical\n"
"                      reads a record stands for; each counts that many times\n"
"  -v                  verbose progress\n"
"  -h, --help          show this help\n"
"  --version           print version\n"
"\nEach paired alignment has weight 0.5; unpaired alignments have weight 1.\n"
"Duplicate, QC-fail and supplementary flags do not exclude reads by themselves.\n"
"SAM-correct CIGAR coordinates are used. Unsupported HOMER features are errors.\n"
"Automatic fragment estimation and HOMER QC files require a HOMER update pass.\n");
}

static int parse_int(const char *flag, const char *s) {
  char *end = NULL;
  errno = 0;
  long value = strtol(s, &end, 10);
  if (errno || end == s || *end != '\0' || value < INT_MIN || value > INT_MAX)
    quit("Invalid integer for %s: %s", flag, s);
  return (int) value;
}

static double parse_number(const char *flag, const char *s) {
  char *end = NULL;
  errno = 0;
  double value = strtod(s, &end);
  if (errno || end == s || *end != '\0' || !isfinite(value))
    quit("Invalid number for %s: %s", flag, s);
  return value;
}

static const char *next_arg(int argc, char **argv, int *i) {
  if (*i + 1 >= argc) quit("%s requires a value.", argv[*i]);
  return argv[++*i];
}

static void parse_args(int argc, char **argv, opts_t *opts) {
  for (int i = 1; i < argc; i++) {
    const char *a = argv[i];
    if (!strcmp(a, "-h") || !strcmp(a, "--help")) {
      usage(stdout);
      exit(EXIT_SUCCESS);
    } else if (!strcmp(a, "--version")) {
      puts("bam2td " BAM2TD_VERSION);
      exit(EXIT_SUCCESS);
    } else if (!strcmp(a, "-genome")) {
      opts->genome = next_arg(argc, argv, &i);
    } else if (!strcmp(a, "-name")) {
      opts->name = next_arg(argc, argv, &i);
    } else if (!strcmp(a, "-format")) {
      const char *format = next_arg(argc, argv, &i);
      if (strcmp(format, "sam") && strcmp(format, "bam") && strcmp(format, "cram"))
        quit("Unsupported format '%s'; only SAM/BAM/CRAM input is supported.", format);
    } else if (!strcmp(a, "-mapq")) {
      opts->mapq = parse_number(a, next_arg(argc, argv, &i));
    } else if (!strcmp(a, "-minlen")) {
      opts->min_len = parse_int(a, next_arg(argc, argv, &i));
    } else if (!strcmp(a, "-maxlen")) {
      opts->max_len = parse_int(a, next_arg(argc, argv, &i));
    } else if (!strcmp(a, "-tbp")) {
      opts->tbp = parse_number(a, next_arg(argc, argv, &i));
      if (opts->tbp < 0) quit("-tbp must be nonnegative.");
    } else if (!strcmp(a, "-precision")) {
      opts->precision = parse_int(a, next_arg(argc, argv, &i));
      if (opts->precision < 1 || opts->precision > 3) quit("-precision must be 1, 2, or 3.");
    } else if (!strcmp(a, "-mis")) {
      opts->mis = parse_int(a, next_arg(argc, argv, &i));
    } else if (!strcmp(a, "-p")) {
      opts->threads = parse_int(a, next_arg(argc, argv, &i));
      if (opts->threads < 1) quit("-p must be positive.");
    } else if (!strcmp(a, "-fragLength") || !strcmp(a, "-len")) {
      const char *value = next_arg(argc, argv, &i);
      opts->pe_length = false;
      if (!strcmp(value, "given")) opts->fraglen = -12345; // HOMER sentinel
      else if (!strcmp(value, "pe") || !strcmp(value, "PE")) {
        opts->pe_length = true;
        opts->fraglen = -123456; // HOMER PE-length sentinel
      } else {
        opts->fraglen = parse_int(a, value);
        if (opts->fraglen < 1) quit("%s must be positive, given, or pe.", a);
      }
      opts->fraglen_set = true;
    } else if (!strcmp(a, "-unique")) opts->mode = MODE_UNIQUE;
    else if (!strcmp(a, "-keepOne") || !strcmp(a, "-keep")) opts->mode = MODE_KEEPONE;
    else if (!strcmp(a, "-keepAll")) opts->mode = MODE_KEEPALL;
    else if (!strcmp(a, "-read1")) opts->read_filter = 1;
    else if (!strcmp(a, "-read2")) opts->read_filter = 2;
    else if (!strcmp(a, "-flip")) opts->flip = true;
    else if (!strcmp(a, "-sspe")) opts->sspe = true;
    else if (!strcmp(a, "-single")) opts->single_file = true;
    else if (!strcmp(a, "-omitSN")) opts->omit_sn = true;
    else if (!strcmp(a, "-rmsoft")) opts->omit_sn = false;
    else if (!strcmp(a, "-collapsed")) opts->collapsed = true;
    else if (!strcmp(a, "-v")) opts->v = true;
    else if (a[0] == '-' && a[1] != '\0') {
      quit("Unsupported option: %s. Only the import options listed by -h are supported; use HOMER for other features.", a);
    } else if (opts->output_dir == NULL) opts->output_dir = a;
    else if (opts->input == NULL) opts->input = a;
    else quit("Only one alignment input is supported; unexpected argument '%s'.", a);
  }
  if (opts->output_dir == NULL) quit("No output directory (try -h).");
  if (opts->input == NULL) quit("No input file (try -h).");
  if (!opts->fraglen_set)
    warn("Automatic fragment estimation is not implemented; using metadata length %d. Set -fragLength explicitly or run HOMER -update for estimation.", DEFAULT_FRAGLEN);
}

// Sorted-input check --------------------------------------------------------

static bool header_is_coord_sorted(bam_hdr_t *hdr) {
  const char *t = sam_hdr_str(hdr);
  if (t == NULL) return false;
  for (const char *p = t; *p != '\0'; ) {
    if (p[0] == '@' && p[1] == 'H' && p[2] == 'D' && (p[3] == '\t' || p[3] == ' ')) {
      const char *eol = strchr(p, '\n');
      if (eol == NULL) eol = p + strlen(p);
      for (const char *q = p; q + 3 <= eol; q++) {
        if (q[0] == 'S' && q[1] == 'O' && q[2] == ':') {
          const char *v = q + 3;
          const char *ve = v;
          while (ve < eol && *ve != '\t' && *ve != ' ' && *ve != '\n') ve++;
          return (ve - v == 10) && memcmp(v, "coordinate", 10) == 0;
        }
      }
      return false;
    }
    while (*p != '\0' && *p != '\n') p++;
    if (*p == '\n') p++;
  }
  return false;
}

// Per-read pipeline ---------------------------------------------------------

#define is_rev(b)    (((b)->core.flag & BAM_FREVERSE) != 0)
#define is_paired(b) (((b)->core.flag & BAM_FPAIRED) != 0)

typedef struct tag_t {
  int32_t tid;
  hts_pos_t pos;                // 0-based oriented terminal aligned base
  int8_t strand;
  int32_t len;
  bool half_weight;
} tag_t;

// HOMER filters read length before extracting the terminal CIGAR block.
static hts_pos_t input_length(const bam1_t *b, const opts_t *opts) {
  hts_pos_t length = b->core.l_qseq > 0 ? b->core.l_qseq : 1; // SAM SEQ="*"
  if (opts->pe_length && b->core.isize != 0) {
    if (b->core.isize == INT64_MIN) return INT64_MAX;
    length = b->core.isize < 0 ? -b->core.isize : b->core.isize;
  }
  return length;
}

static bool passes_filters(const bam1_t *b, const opts_t *opts) {
  const uint16_t flags = b->core.flag;
  if ((flags & BAM_FUNMAP) || b->core.tid < 0 || b->core.pos < 0 || !b->core.n_cigar)
    return false;
  if (opts->read_filter == 1 && (flags & BAM_FREAD2)) return false;
  if (opts->read_filter == 2 && !(flags & BAM_FREAD2)) return false;
  const hts_pos_t length = input_length(b, opts);
  if (length < opts->min_len || length > opts->max_len) return false;
  if (opts->mode != MODE_KEEPALL && (flags & BAM_FSECONDARY)) return false;
  if (opts->mode == MODE_UNIQUE) {
    if (opts->mapq >= 0) {
      if (b->core.qual < opts->mapq) return false;
    } else {
      const uint8_t *x0 = bam_aux_get(b, "X0");
      const uint8_t *as = bam_aux_get(b, "AS");
      const uint8_t *xs = bam_aux_get(b, "XS");
      if (x0 && bam_aux2i(x0) != 1) return false;
      const double best = as ? bam_aux2i(as) : -1e8;
      const double second = xs ? bam_aux2i(xs) : -1e9;
      if (best <= second) return false;
    }
  }
  if (opts->mis >= 0) {
    const uint8_t *aux = bam_aux_get(b, "MD");
    const char *md = aux ? bam_aux2Z(aux) : NULL;
    int mismatches = 0;
    if (md) {
      for (const char *c = md; *c; c++)
        if ((*c >= 'A' && *c <= 'Z') || (*c >= 'a' && *c <= 'z')) mismatches++;
    }
    if (mismatches > opts->mis) return false;
  }
  return true;
}

// Preserve each alignment rather than collapsing pairs through TLEN.
// Select the terminal aligned block AFTER orienting the tag to the RNA strand.
// Introns/deletions split blocks; insertions/clips/padding do not consume reference.
// Unlike HOMER's legacy parser, X consumes aligned reference, I does not move the
// reference backwards, and H/P do not advance it.
static bool compute_tag(const bam1_t *b, const opts_t *opts, tag_t *out) {
  const uint16_t flags = b->core.flag;
  int strand = is_rev(b) ? 1 : 0;
  if (opts->sspe && (flags & BAM_FREAD2)) strand ^= 1;
  if (opts->flip) strand ^= 1;

  const uint32_t *cigar = bam_get_cigar(b);
  hts_pos_t ref = b->core.pos;
  hts_pos_t first_start = -1, first_end = -1;
  hts_pos_t last_start = -1, last_end = -1;
  bool active = false, first_block = true;
  for (uint32_t i = 0; i < b->core.n_cigar; i++) {
    const int op = bam_cigar_op(cigar[i]);
    const hts_pos_t length = bam_cigar_oplen(cigar[i]);
    if (opts->omit_sn && (op == BAM_CSOFT_CLIP || op == BAM_CREF_SKIP)) return false;
    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
      if (first_start < 0) first_start = ref;
      if (!active) last_start = ref;
      ref += length;
      last_end = ref;
      if (first_block) first_end = ref;
      active = true;
    } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
      ref += length;
      active = false;
      if (first_start >= 0) first_block = false;
    } else if (op != BAM_CINS && op != BAM_CSOFT_CLIP &&
               op != BAM_CHARD_CLIP && op != BAM_CPAD) {
      quit("Unsupported CIGAR operation for read '%s'.", bam_get_qname(b));
    }
  }
  if (first_start < 0) return false; // no aligned query bases
  const hts_pos_t start = strand ? last_start : first_start;
  const hts_pos_t end = strand ? last_end : first_end;
  const hts_pos_t length = opts->pe_length ? input_length(b, opts) : end - start;
  if (length <= 0 || length > INT32_MAX) return false;

  out->tid = b->core.tid;
  out->pos = strand ? end - 1 : start;
  out->strand = (int8_t) strand;
  out->len = (int32_t) length;
  // Match HOMER's alignment weighting, including orphan/improper paired reads.
  // A complete pair contributes one tag only when both alignments pass filters.
  out->half_weight = is_paired(b);
  return true;
}

// With -collapsed, the number of reads an alignment stands for, from the _x<count> at the
// end of its name: reads collapsed to one record per distinct sequence before alignment.
static uint64_t collapsed_count(const bam1_t *b) {
  const char *name = bam_get_qname(b);
  const char *x = strrchr(name, '_');
  if (x != NULL && x[1] == 'x' && x[2] >= '0' && x[2] <= '9') {
    char *end = NULL;
    errno = 0;
    const unsigned long long n = strtoull(x + 2, &end, 10);
    if (!errno && *end == '\0' && n > 0) return (uint64_t) n;
  }
  quit("Read '%s' has no _x<count> at the end of its name, which -collapsed needs.", name);
  return 0;
}

// Writers -------------------------------------------------------------------

typedef struct chr_stats_t {
  int64_t   unique_pos;
  double    total_tags;
  double    max_tbp;
  hts_pos_t max_pos_1based;   // HOMER's "appearentSize": max 1-based tag pos
                              // emitted to this chr's tag file. Sums to
                              // gsizeEstimate.
} chr_stats_t;

static char *sanitize_chr_filename(const char *name) {
  const size_t n = strlen(name);
  char *s = alloc(n + 1);
  bool warned = false;
  for (size_t i = 0; i < n; i++) {
    unsigned char c = (unsigned char) name[i];
    if (c == '/') {
      s[i] = '_';
      if (!warned) {
        warn("Replaced '/' in chr name '%s'.", name);
        warned = true;
      }
    } else {
      s[i] = (char) c;
    }
  }
  s[n] = '\0';
  return s;
}

// Histogram for medianTagsPerPosition, in half-tag units for paired alignment weights.
// The last bin is overflow; the median is exact below 4095 tags per bucket.
#define MEDIAN_HIST_CAP 8191
static int64_t median_hist[MEDIAN_HIST_CAP];

static inline void median_hist_record(double count) {
  int b = count >= (MEDIAN_HIST_CAP - 1) / 2.0
            ? MEDIAN_HIST_CAP - 1 : (int) (count * 2.0 + 0.5);
  if (b < 0) b = 0;
  if (b >= MEDIAN_HIST_CAP) b = MEDIAN_HIST_CAP - 1;
  median_hist[b]++;
}

static double median_hist_value(void) {
  int64_t total = 0;
  for (int i = 0; i < MEDIAN_HIST_CAP; i++) total += median_hist[i];
  if (total == 0) return 0;
  int64_t half = (total + 1) / 2;
  int64_t cum = 0;
  for (int i = 0; i < MEDIAN_HIST_CAP; i++) {
    cum += median_hist[i];
    if (cum >= half) return i / 2.0;
  }
  return 0;
}

// chr_stream: buffers all tags for the current chromosome, sorts by
// (pos, strand, length) at the chromosome boundary, then emits one line per
// unique (pos, strand, length) tuple. Mirrors HOMER's makeTagDirectory,
// which never collapses across read lengths.
//
// Tags are normally buffered as packed 64-bit keys whose unsigned order is
// the (pos, strand, length) order, so they can be radix sorted:
//
//   bits 33-63  pos (0-based, must fit in 31 bits)
//   bit  32     strand
//   bits 1-31   length (compute_tag guarantees 1..INT32_MAX)
//   bit  0      half_weight
//
// half_weight sits below the grouping fields, so it only affects the order
// of tags that collapse into the same record, and summing their 0.5 and 1.0
// weights is exact in any order. A tag whose position does not fit (only
// possible with SAM/CRAM and chromosomes over 2 Gbp) goes into the wide
// buffer, and that chromosome then falls back to qsort on tag_t.
#define KEY_POS_SHIFT  33
#define KEY_POS_MAX    ((hts_pos_t) INT32_MAX)

static inline uint64_t tag_key(const tag_t *t) {
  return ((uint64_t) t->pos << KEY_POS_SHIFT)
       | ((uint64_t) (t->strand != 0) << 32)
       | ((uint64_t) (uint32_t) t->len << 1)
       | (uint64_t) t->half_weight;
}

static inline void key_to_tag(uint64_t key, tag_t *t) {
  t->pos         = (hts_pos_t) (key >> KEY_POS_SHIFT);
  t->strand      = (int8_t) ((key >> 32) & 1);
  t->len         = (int32_t) ((key >> 1) & 0x7FFFFFFF);
  t->half_weight = (key & 1) != 0;
}

typedef struct chr_stream_t {
  const char  *out_dir;
  bam_hdr_t   *hdr;
  int          precision;
  double       tbp;            // 0 = unbounded
  FILE        *single_fp;      // HOMER -single: shared genome.tags.tsv
  chr_stats_t *stats;          // indexed by tid
  int          cur_tid;        // -1 = not started
  uint64_t    *keys;           // packed tags
  uint64_t    *scratch;        // radix sort buffer, same capacity as keys
  size_t       n;
  size_t       cap;
  tag_t       *wide;           // tags that do not fit a packed key
  size_t       n_wide;
  size_t       cap_wide;
} chr_stream_t;

static int tag_pos_strand_len_cmp(const void *a, const void *b) {
  const tag_t *x = (const tag_t *) a;
  const tag_t *y = (const tag_t *) b;
  if (x->pos    < y->pos)    return -1;
  if (x->pos    > y->pos)    return  1;
  if (x->strand != y->strand) return (int) x->strand - (int) y->strand;
  if (x->len    < y->len)    return -1;
  if (x->len    > y->len)    return  1;
  return 0;
}

static int u64_cmp(const void *a, const void *b) {
  const uint64_t x = *(const uint64_t *) a;
  const uint64_t y = *(const uint64_t *) b;
  return (x > y) - (x < y);
}

// Below this many keys, clearing the 16-bit digit histograms costs more than
// a comparison sort (matters for assemblies with many small contigs).
#define RADIX_MIN_N 4096

// LSD radix sort on 16-bit digits, skipping digits that are identical in
// every key. Returns whichever of keys/tmp ends up holding the sorted keys.
static uint64_t *sort_keys(uint64_t *keys, uint64_t *tmp, size_t n) {
  if (n < RADIX_MIN_N) {
    qsort(keys, n, sizeof(uint64_t), u64_cmp);
    return keys;
  }
  static size_t count[1 << 16];
  uint64_t any = 0, all = ~(uint64_t) 0;
  for (size_t i = 0; i < n; i++) {
    any |= keys[i];
    all &= keys[i];
  }
  const uint64_t varying = any ^ all;
  for (int shift = 0; shift < 64; shift += 16) {
    if (((varying >> shift) & 0xFFFF) == 0) continue;
    memset(count, 0, sizeof(count));
    for (size_t i = 0; i < n; i++) count[(keys[i] >> shift) & 0xFFFF]++;
    size_t sum = 0;
    for (size_t d = 0; d < (1 << 16); d++) {
      const size_t c = count[d];
      count[d] = sum;
      sum += c;
    }
    for (size_t i = 0; i < n; i++) tmp[count[(keys[i] >> shift) & 0xFFFF]++] = keys[i];
    uint64_t *t = keys;
    keys = tmp;
    tmp = t;
  }
  return keys;
}

static void write_tag_record(chr_stream_t *s, FILE *fp, const char *name,
                             hts_pos_t pos, int strand, int32_t len, double count) {
  chr_stats_t *cs = &s->stats[s->cur_tid];
  median_hist_record(count); // before capping; monotone cap applied to median later
  if (s->tbp > 0 && count > s->tbp) count = s->tbp;
  fprintf(fp, "\t%s\t%" PRId64 "\t%d\t%.*f\t%d\n",
          name, (int64_t) (pos + 1), strand,
          s->precision, count, (int) len);
  cs->unique_pos += 1;
  cs->total_tags += count;
  if (count > cs->max_tbp) cs->max_tbp = count;
  const hts_pos_t pos_1b = pos + 1;
  if (pos_1b > cs->max_pos_1based) cs->max_pos_1based = pos_1b;
}

static void chr_stream_grow_wide(chr_stream_t *s, size_t need) {
  if (need <= s->cap_wide) return;
  size_t cap = s->cap_wide ? s->cap_wide : 1024;
  while (cap < need) cap *= 2;
  tag_t *nb = realloc(s->wide, cap * sizeof(tag_t));
  if (nb == NULL) quit("Out of memory (chr buffer %zu tags).", cap);
  s->wide = nb;
  s->cap_wide = cap;
}

static void chr_stream_flush(chr_stream_t *s) {
  if ((s->n == 0 && s->n_wide == 0) || s->cur_tid < 0) {
    s->n = s->n_wide = 0;
    return;
  }

  const char *name = s->hdr->target_name[s->cur_tid];
  FILE *fp = s->single_fp;
  if (fp == NULL) {
    char *fname = sanitize_chr_filename(name);
    size_t need = strlen(s->out_dir) + 1 + strlen(fname) + sizeof(".tags.tsv");
    char *path = alloc(need);
    snprintf(path, need, "%s/%s.tags.tsv", s->out_dir, fname);
    fp = fopen(path, "w");
    if (fp == NULL) quit("Cannot open '%s' for writing: %s", path, strerror(errno));
    free(path);
    free(fname);
  }

  if (s->n_wide == 0) {
    const uint64_t *keys = sort_keys(s->keys, s->scratch, s->n);
    size_t i = 0;
    while (i < s->n) {
      const uint64_t group = keys[i] >> 1;
      double count = 0.0;
      while (i < s->n && (keys[i] >> 1) == group) {
        count += (keys[i] & 1) ? 0.5 : 1.0;
        i++;
      }
      tag_t t;
      key_to_tag(keys[i - 1], &t);
      write_tag_record(s, fp, name, t.pos, t.strand, t.len, count);
    }
  } else {
    chr_stream_grow_wide(s, s->n_wide + s->n);
    for (size_t i = 0; i < s->n; i++) key_to_tag(s->keys[i], &s->wide[s->n_wide++]);
    qsort(s->wide, s->n_wide, sizeof(tag_t), tag_pos_strand_len_cmp);
    size_t i = 0;
    while (i < s->n_wide) {
      const hts_pos_t pos    = s->wide[i].pos;
      const int8_t    strand = s->wide[i].strand;
      const int32_t   len    = s->wide[i].len;
      double          count  = 0.0;
      while (i < s->n_wide
             && s->wide[i].pos    == pos
             && s->wide[i].strand == strand
             && s->wide[i].len    == len) {
        count += s->wide[i].half_weight ? 0.5 : 1.0;
        i++;
      }
      write_tag_record(s, fp, name, pos, strand, len, count);
    }
  }
  if (s->single_fp == NULL) fclose(fp);
  s->n = s->n_wide = 0;
}

static void chr_stream_emit(chr_stream_t *s, const tag_t *t) {
  if (s->cur_tid != t->tid) {
    if (s->cur_tid >= 0) chr_stream_flush(s);
    s->cur_tid = t->tid;
  }
  if (t->pos > KEY_POS_MAX) {
    chr_stream_grow_wide(s, s->n_wide + 1);
    s->wide[s->n_wide++] = *t;
    return;
  }
  if (s->n == s->cap) {
    s->cap = s->cap ? s->cap * 2 : 65536;
    uint64_t *nk = realloc(s->keys, s->cap * sizeof(uint64_t));
    if (nk == NULL) quit("Out of memory (chr buffer %zu tags).", s->cap);
    s->keys = nk;
    // The scratch contents are dead between flushes, so skip realloc's copy.
    free(s->scratch);
    s->scratch = malloc(s->cap * sizeof(uint64_t));
    if (s->scratch == NULL) quit("Out of memory (chr buffer %zu tags).", s->cap);
  }
  s->keys[s->n++] = tag_key(t);
}

static void chr_stream_close(chr_stream_t *s) {
  chr_stream_flush(s);
  free(s->keys);
  free(s->scratch);
  free(s->wide);
  s->keys = s->scratch = NULL;
  s->wide = NULL;
  s->cap = s->cap_wide = 0;
  if (s->single_fp != NULL) fclose(s->single_fp);
}

// tagInfo.txt writer --------------------------------------------------------

static void write_tag_info(const opts_t *opts, bam_hdr_t *hdr,
                           chr_stats_t *stats, int n_targets,
                           double avg_tag_len,
                           int argc, char **argv)
{
  size_t need = strlen(opts->output_dir) + sizeof("/tagInfo.txt");
  char *path = alloc(need);
  snprintf(path, need, "%s/tagInfo.txt", opts->output_dir);
  FILE *fp = fopen(path, "w");
  if (fp == NULL) quit("Cannot open '%s': %s", path, strerror(errno));
  free(path);

  // gsizeEstimate mirrors HOMER: sum of the largest tag position emitted on
  // each chromosome (its `appearentSize`), not the full @SQ LN values from
  // the BAM header.
  int64_t total_unique = 0;
  double  total_tags   = 0.0;
  int64_t genome_size  = 0;
  for (int t = 0; t < n_targets; t++) {
    total_unique += stats[t].unique_pos;
    total_tags   += stats[t].total_tags;
    genome_size  += (int64_t) stats[t].max_pos_1based;
  }
  const double tags_per_bp = genome_size > 0
                               ? total_tags / (double) genome_size : 0.0;
  const double avg_per_pos = total_unique > 0
                               ? total_tags / (double) total_unique : 0.0;
  double median_tpp = median_hist_value();
  if (opts->tbp > 0 && median_tpp > opts->tbp) median_tpp = opts->tbp;

  // HOMER's layout: row 1 is a 3-column header, row 2 is the summary row
  // (genome name, total unique, total tags), then key=value metadata, then
  // 3-column per-chromosome rows, then a cmd= trailer. HOMER prefixes
  // `genome=` to the value only when `-genome <name>` was supplied;
  // otherwise the first cell is the bare literal `genome`.
  fprintf(fp, "%s%s\tUnique Positions\tTotal Tags\n",
          opts->name ? "name=" : "", opts->name ? opts->name : "name");
  if (opts->genome != NULL) {
    fprintf(fp, "genome=%s\t%" PRId64 "\t%.1f\n",
            opts->genome, total_unique, total_tags);
  } else {
    fprintf(fp, "genome\t%" PRId64 "\t%.1f\n", total_unique, total_tags);
  }

  // HOMER pads every single-cell line with two trailing tabs so the file
  // visually keeps three "columns". We match that padding to stay diff-clean
  // against makeTagDirectory output.
  fprintf(fp, "fragmentLengthEstimate=%d\t\t\n",
          opts->fraglen);
  fprintf(fp, "peakSizeEstimate=%d\t\t\n",
          opts->fraglen > 0 ? opts->fraglen : DEFAULT_FRAGLEN);
  fprintf(fp, "tagsPerBP=%.6f\t\t\n", tags_per_bp);
  fprintf(fp, "averageTagsPerPosition=%.3f\t\t\n", avg_per_pos);
  fprintf(fp, "medianTagsPerPosition=%g\t\t\n", median_tpp);
  fprintf(fp, "averageTagLength=%.3f\t\t\n", avg_tag_len);
  fprintf(fp, "gsizeEstimate=%" PRId64 "\t\t\n", genome_size);
  fprintf(fp, "averageFragmentGCcontent=%.3f\t\t\n", -1.0);

  if (opts->single_file) fprintf(fp, "singleTagFile=true\t\t\n");
  for (int t = 0; t < n_targets; t++) {
    if (stats[t].unique_pos == 0) continue;
    fprintf(fp, "%s\t%" PRId64 "\t%.1f\n",
            hdr->target_name[t],
            stats[t].unique_pos,
            stats[t].total_tags);
  }

  fputs("cmd=", fp);
  for (int i = 0; i < argc; i++) {
    if (i > 0) fputc(' ', fp);
    fputs(argv[i], fp);
  }
  fputs("\t\t\n", fp);
  fclose(fp);
}

// Like HOMER, a new import replaces tag records from the previous import.
// Do this only after successfully opening and validating the alignment header.
// Keep unrelated files, but also remove the old bam2td-only petag.tsv artifact.
static void prepare_output(const char *directory) {
  if (mkdir(directory, 0777) < 0 && errno != EEXIST)
    quit("Cannot create directory '%s': %s", directory, strerror(errno));
  DIR *dir = opendir(directory);
  if (!dir) quit("Cannot open output directory '%s': %s", directory, strerror(errno));
  struct dirent *entry;
  while ((entry = readdir(dir)) != NULL) {
    const char *name = entry->d_name;
    const size_t n = strlen(name);
    if (!((n >= 9 && !strcmp(name + n - 9, ".tags.tsv")) ||
          !strcmp(name, "petag.tsv") || !strcmp(name, "tagInfo.txt"))) continue;
    size_t need = strlen(directory) + n + 2;
    char *path = alloc(need);
    snprintf(path, need, "%s/%s", directory, name);
    if (unlink(path) < 0) quit("Cannot replace '%s': %s", path, strerror(errno));
    free(path);
  }
  closedir(dir);
}

// Main loop -----------------------------------------------------------------

int main(int argc, char **argv) {
  const time_t time_start = time(NULL);
  setlocale(LC_NUMERIC, "en_US.UTF-8");   // enable %' thousands separators

  opts_t opts_storage = default_opts();
  opts_t *opts = &opts_storage;
  parse_args(argc, argv, opts);

  htsFile *bam = hts_open(opts->input, "r");
  if (bam == NULL) quit("Failed to open '%s'.", opts->input);
  if (opts->threads > 1) hts_set_threads(bam, opts->threads);

  bam_hdr_t *hdr = sam_hdr_read(bam);
  if (hdr == NULL) quit("Failed to read header from '%s'.", opts->input);
  if (!header_is_coord_sorted(hdr)) {
    quit("Input must be coordinate-sorted (@HD SO:coordinate).");
  }
  if (hdr->n_targets <= 0) quit("No reference sequences in header.");
  prepare_output(opts->output_dir);

  const int n_targets = hdr->n_targets;
  chr_stats_t *cstats = alloc(sizeof(chr_stats_t) * (size_t) n_targets);

  chr_stream_t chr_stream = {0};
  chr_stream.out_dir   = opts->output_dir;
  chr_stream.hdr       = hdr;
  chr_stream.precision = opts->precision;
  chr_stream.tbp       = opts->tbp;
  chr_stream.stats     = cstats;
  chr_stream.cur_tid   = -1;

  if (opts->single_file) {
    size_t need = strlen(opts->output_dir) + sizeof("/genome.tags.tsv");
    char *path = alloc(need);
    snprintf(path, need, "%s/genome.tags.tsv", opts->output_dir);
    chr_stream.single_fp = fopen(path, "w");
    if (!chr_stream.single_fp) quit("Cannot open '%s': %s", path, strerror(errno));
    free(path);
  }

  bam1_t *aln = bam_init1();
  if (aln == NULL) quit("Out of memory.");

  double  global_len_sum = 0.0;
  double  global_weight  = 0.0;
  int64_t global_len_n   = 0;
  int     ret;

  msg("Reading %s\n", opts->input);

  while ((ret = sam_read1(bam, hdr, aln)) >= 0) {
    if (!passes_filters(aln, opts)) continue;
    tag_t tag;
    if (!compute_tag(aln, opts, &tag)) continue;

    // A collapsed record is emitted once per read it stands for, so the output is
    // exactly what the uncollapsed reads would have given.
    const uint64_t copies = opts->collapsed ? collapsed_count(aln) : 1;
    for (uint64_t c = 0; c < copies; c++) chr_stream_emit(&chr_stream, &tag);
    const double weight = (tag.half_weight ? 0.5 : 1.0) * (double) copies;
    global_len_sum += tag.len * weight;
    global_weight += weight;
    global_len_n   += (int64_t) copies;
  }
  if (ret < -1) quit("Alignment input is truncated or unreadable; output is incomplete.");

  chr_stream_close(&chr_stream);

  const double avg_len = global_weight > 0
                           ? global_len_sum / global_weight
                           : 0.0;
  write_tag_info(opts, hdr, cstats, n_targets, avg_len, argc, argv);

  double written_weight = 0.0;
  for (int i = 0; i < n_targets; i++) written_weight += cstats[i].total_tags;
  msg("Wrote tag directory '%s' (%'" PRId64 " alignments, %'.1f weighted tags).\n",
      opts->output_dir, global_len_n, written_weight);

  free(cstats);
  bam_destroy1(aln);
  sam_hdr_destroy(hdr);
  hts_close(bam);

  if (opts->v) {
    fprintf(stderr, "Time elapsed: ");
    print_time(stderr, (time_t) difftime(time(NULL), time_start));
    print_mem(stderr);
  }
  return EXIT_SUCCESS;
}
