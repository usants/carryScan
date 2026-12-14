/* bait.c - k-mer bait for Stage 4: keep read pairs touching target regions.
 *
 *   bait build <targets.fa> <ref.fa> <out.kset> <default_max>
 *       Canonical 31-mers of every target sequence. A header may carry "|max=N" to set that
 *       sequence's own ceiling. The whole reference is then streamed and each target k-mer's
 *       genome count taken; a k-mer is kept when count <= the largest ceiling of the sequences
 *       holding it (count 0 is kept: e.g. HLA alleles absent from the reference).
 *       Ceiling 0 means keep regardless of count (repeat-unit k-mers).
 *   bait grab <in.kset> <R1.fq[.gz]> <R2.fq[.gz]> <out_prefix> [stride]
 *       Streams both FASTQs in lockstep (pigz/gzip -dc), samples every <stride>-th k-mer of each
 *       read (default 8: any read overlapping a target by >= 38 bp is caught) and writes pairs where
 *       either mate hits to <out_prefix>_R1.fastq.gz / _R2.fastq.gz (pigz -1). Progress to stderr.
 *   bait stats <in.kset>
 *
 * Build: cc -O3 -o bait bait.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define K 31
static const uint64_t KMASK = (1ULL << (2 * K)) - 1;

static int code[256];
static void init_code(void) {
    for (int i = 0; i < 256; i++) code[i] = -1;
    code['A'] = code['a'] = 0; code['C'] = code['c'] = 1;
    code['G'] = code['g'] = 2; code['T'] = code['t'] = 3;
}

/* ---- open-addressing hash set of canonical k-mers (key stored +1 so 0 = empty) */
typedef struct { uint64_t *k; uint16_t *mx; uint16_t *cnt; uint64_t cap, n; } kset_t;

static inline uint64_t mix(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
    return x;
}
static void ks_init(kset_t *s, uint64_t want, int with_counts) {
    uint64_t c = 1; while (c < want * 2) c <<= 1;
    s->cap = c; s->n = 0;
    s->k = calloc(c, 8);
    s->mx = with_counts ? calloc(c, 2) : NULL;
    s->cnt = with_counts ? calloc(c, 2) : NULL;
    if (!s->k || (with_counts && (!s->mx || !s->cnt))) { fprintf(stderr, "out of memory (%llu slots)\n", (unsigned long long)c); exit(2); }
}
static inline int64_t ks_find(const kset_t *s, uint64_t key) {
    uint64_t kk = key + 1, m = s->cap - 1, i = mix(key) & m;
    while (s->k[i]) { if (s->k[i] == kk) return (int64_t)i; i = (i + 1) & m; }
    return -1;
}
static inline int64_t ks_put(kset_t *s, uint64_t key) {
    uint64_t kk = key + 1, m = s->cap - 1, i = mix(key) & m;
    while (s->k[i]) { if (s->k[i] == kk) return (int64_t)i; i = (i + 1) & m; }
    s->k[i] = kk; s->n++;
    return (int64_t)i;
}
static void ks_grow(kset_t *s) {
    kset_t t; uint64_t oc = s->cap;
    t.cap = oc * 2; t.n = 0;
    t.k = calloc(t.cap, 8);
    t.mx = s->mx ? calloc(t.cap, 2) : NULL;
    t.cnt = s->cnt ? calloc(t.cap, 2) : NULL;
    if (!t.k || (s->mx && (!t.mx || !t.cnt))) { fprintf(stderr, "out of memory growing to %llu slots\n", (unsigned long long)t.cap); exit(2); }
    for (uint64_t i = 0; i < oc; i++) {
        if (!s->k[i]) continue;
        int64_t j = ks_put(&t, s->k[i] - 1);
        if (t.mx) { t.mx[j] = s->mx[i]; t.cnt[j] = s->cnt[i]; }
    }
    free(s->k); free(s->mx); free(s->cnt);
    *s = t;
}
static inline int64_t ks_put_grow(kset_t *s, uint64_t key) {
    if ((s->n + 1) * 10 > s->cap * 7) ks_grow(s);
    return ks_put(s, key);
}

/* ---- FASTA streaming: calls fn(seq, len) per record, with the header */
typedef void (*seqfn)(const char *hdr, const char *seq, size_t len, void *ud);
static void fasta_each(const char *path, seqfn fn, void *ud) {
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(2); }
    size_t cap = 1 << 20, len = 0; char *seq = malloc(cap); char hdr[4096] = "";
    char *line = NULL; size_t lc = 0; ssize_t r; int have = 0;
    while ((r = getline(&line, &lc, f)) >= 0) {
        if (line[0] == '>') {
            if (have) fn(hdr, seq, len, ud);
            strncpy(hdr, line + 1, sizeof hdr - 1); hdr[strcspn(hdr, "\r\n")] = 0;
            len = 0; have = 1; continue;
        }
        while (r > 0 && (line[r - 1] == '\n' || line[r - 1] == '\r')) r--;
        if (len + r + 1 > cap) { while (len + r + 1 > cap) cap *= 2; seq = realloc(seq, cap); if (!seq) { fprintf(stderr, "oom\n"); exit(2); } }
        memcpy(seq + len, line, r); len += r;
    }
    if (have) fn(hdr, seq, len, ud);
    free(line); free(seq); fclose(f);
}

typedef struct { kset_t *s; int mode; uint64_t total; } bctx;

static int hdr_max(const char *h, int dflt) {
    const char *p = strstr(h, "|max=");
    return p ? atoi(p + 5) : dflt;
}
static int g_default_max = 8;

static void add_target(const char *hdr, const char *seq, size_t len, void *ud) {
    bctx *c = ud; int mx = hdr_max(hdr, g_default_max);
    uint16_t m = mx <= 0 ? 0xFFFF : (mx > 65534 ? 65534 : mx);
    uint64_t fw = 0, rv = 0; int l = 0;
    for (size_t i = 0; i < len; i++) {
        int b = code[(unsigned char)seq[i]];
        if (b < 0) { l = 0; fw = rv = 0; continue; }
        fw = ((fw << 2) | b) & KMASK; rv = (rv >> 2) | ((uint64_t)(3 - b) << (2 * K - 2));
        if (++l >= K) {
            uint64_t cm = fw < rv ? fw : rv;
            int64_t j = ks_put_grow(c->s, cm);
            if (m > c->s->mx[j]) c->s->mx[j] = m;
        }
    }
}
static void count_ref(const char *hdr, const char *seq, size_t len, void *ud) {
    bctx *c = ud; uint64_t fw = 0, rv = 0; int l = 0;
    fprintf(stderr, "  counting in %.40s (%zu bp)\n", hdr, len);
    for (size_t i = 0; i < len; i++) {
        int b = code[(unsigned char)seq[i]];
        if (b < 0) { l = 0; fw = rv = 0; continue; }
        fw = ((fw << 2) | b) & KMASK; rv = (rv >> 2) | ((uint64_t)(3 - b) << (2 * K - 2));
        if (++l >= K) {
            uint64_t cm = fw < rv ? fw : rv;
            int64_t j = ks_find(c->s, cm);
            if (j >= 0 && c->s->cnt[j] < 65535) c->s->cnt[j]++;
        }
    }
}
static void count_len(const char *hdr, const char *seq, size_t len, void *ud) { ((bctx *)ud)->total += len; (void)hdr; (void)seq; }

static int cmpu64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b; return x < y ? -1 : x > y;
}

static int do_build(const char *tfa, const char *ref, const char *out, int dmax) {
    g_default_max = dmax;
    bctx c = {0}; kset_t s;
    fasta_each(tfa, count_len, &c);
    fprintf(stderr, "targets: %llu bp\n", (unsigned long long)c.total);
    ks_init(&s, (c.total >> 3) + 1024, 1); c.s = &s;
    fasta_each(tfa, add_target, &c);
    fprintf(stderr, "distinct target k-mers: %llu; counting them across the reference...\n", (unsigned long long)s.n);
    fasta_each(ref, count_ref, &c);
    uint64_t kept = 0, dropped = 0, *arr = malloc(s.n * 8);
    uint64_t hist[6] = {0};
    for (uint64_t i = 0; i < s.cap; i++) {
        if (!s.k[i]) continue;
        uint16_t n = s.cnt[i], m = s.mx[i];
        hist[n == 0 ? 0 : n == 1 ? 1 : n == 2 ? 2 : n <= 8 ? 3 : n <= 100 ? 4 : 5]++;
        if (m == 0xFFFF || n <= m) arr[kept++] = s.k[i] - 1; else dropped++;
    }
    qsort(arr, kept, 8, cmpu64);
    FILE *f = fopen(out, "wb");
    if (!f) { fprintf(stderr, "cannot write %s\n", out); return 2; }
    fwrite("CSBAIT1\0", 1, 8, f); fwrite(&kept, 8, 1, f); fwrite(arr, 8, kept, f); fclose(f);
    fprintf(stderr, "genome count of target k-mers: 0:%llu 1:%llu 2:%llu 3-8:%llu 9-100:%llu >100:%llu\n",
            (unsigned long long)hist[0], (unsigned long long)hist[1], (unsigned long long)hist[2],
            (unsigned long long)hist[3], (unsigned long long)hist[4], (unsigned long long)hist[5]);
    printf("kept %llu k-mers, dropped %llu as too frequent in the genome\n", (unsigned long long)kept, (unsigned long long)dropped);
    return 0;
}

static void load_kset(const char *path, kset_t *s) {
    FILE *f = fopen(path, "rb"); char mg[8]; uint64_t n;
    if (!f || fread(mg, 1, 8, f) != 8 || memcmp(mg, "CSBAIT1", 7) || fread(&n, 8, 1, f) != 1) {
        fprintf(stderr, "bad kset %s\n", path); exit(2);
    }
    ks_init(s, (uint64_t)(n * 0.75) + 1024, 0);
    uint64_t buf[65536], left = n;
    while (left) {
        size_t want = left < 65536 ? left : 65536, got = fread(buf, 8, want, f);
        if (got != want) { fprintf(stderr, "truncated kset\n"); exit(2); }
        for (size_t i = 0; i < got; i++) ks_put_grow(s, buf[i]);
        left -= got;
    }
    fclose(f);
}

static FILE *open_in(const char *p) {
    size_t n = strlen(p);
    if (n > 3 && !strcmp(p + n - 3, ".gz")) {
        char cmd[8192];
        snprintf(cmd, sizeof cmd, "(command -v pigz >/dev/null && pigz -dc '%s' || gzip -dc '%s')", p, p);
        return popen(cmd, "r");
    }
    return fopen(p, "r");
}
static FILE *open_out(const char *p) {
    char cmd[8192];
    snprintf(cmd, sizeof cmd, "(command -v pigz >/dev/null && pigz -1 -p 2 || gzip -1) > '%s'", p);
    return popen(cmd, "w");
}

static inline int read_hits(const kset_t *s, const char *seq, size_t len, int stride) {
    uint64_t fw = 0, rv = 0; int l = 0;
    for (size_t i = 0; i < len; i++) {
        int b = code[(unsigned char)seq[i]];
        if (b < 0) { l = 0; fw = rv = 0; continue; }
        fw = ((fw << 2) | b) & KMASK; rv = (rv >> 2) | ((uint64_t)(3 - b) << (2 * K - 2));
        if (++l >= K && ((l - K) % stride == 0 || i == len - 1)) {
            uint64_t cm = fw < rv ? fw : rv;
            if (ks_find(s, cm) >= 0) return 1;
        }
    }
    return 0;
}

typedef struct { char *l[4]; size_t c[4]; ssize_t n[4]; } rec_t;
static int read_rec(FILE *f, rec_t *r) {
    for (int i = 0; i < 4; i++) {
        r->n[i] = getline(&r->l[i], &r->c[i], f);
        if (r->n[i] < 0) return i == 0 ? 0 : -1;
    }
    if (r->l[0][0] != '@' || r->l[2][0] != '+') return -1;
    return 1;
}

static int do_grab(const char *kpath, const char *r1, const char *r2, const char *pfx, int stride) {
    kset_t s; time_t t0 = time(NULL);
    load_kset(kpath, &s);
    fprintf(stderr, "loaded %llu bait k-mers\n", (unsigned long long)s.n);
    FILE *a = open_in(r1), *b = open_in(r2);
    char o1[4096], o2[4096];
    snprintf(o1, sizeof o1, "%s_R1.fastq.gz", pfx); snprintf(o2, sizeof o2, "%s_R2.fastq.gz", pfx);
    FILE *w1 = open_out(o1), *w2 = open_out(o2);
    if (!a || !b || !w1 || !w2) { fprintf(stderr, "cannot open inputs/outputs\n"); return 2; }
    rec_t x = {0}, y = {0};
    uint64_t n = 0, kept = 0;
    for (;;) {
        int ra = read_rec(a, &x), rb = read_rec(b, &y);
        if (ra == 0 && rb == 0) break;
        if (ra != 1 || rb != 1) { fprintf(stderr, "FASTQ out of step or malformed at pair %llu\n", (unsigned long long)n + 1); return 3; }
        n++;
        size_t la = x.n[1], lb = y.n[1];
        while (la && (x.l[1][la - 1] == '\n' || x.l[1][la - 1] == '\r')) la--;
        while (lb && (y.l[1][lb - 1] == '\n' || y.l[1][lb - 1] == '\r')) lb--;
        if (read_hits(&s, x.l[1], la, stride) || read_hits(&s, y.l[1], lb, stride)) {
            kept++;
            for (int i = 0; i < 4; i++) { fputs(x.l[i], w1); fputs(y.l[i], w2); }
        }
        if ((n & ((1 << 24) - 1)) == 0) {
            double m = difftime(time(NULL), t0) / 60.0;
            fprintf(stderr, "  %llu M pairs read, %llu kept (%.2f%%), %.1f min\n", (unsigned long long)(n >> 20),
                    (unsigned long long)kept, 100.0 * kept / n, m);
        }
    }
    int e1 = pclose(a), e2 = pclose(b), e3 = pclose(w1), e4 = pclose(w2);
    if (e1 || e2) { fprintf(stderr, "decompressor failed (exit %d/%d): a FASTQ may be truncated\n", e1, e2); return 4; }
    if (e3 || e4) { fprintf(stderr, "compressor failed (exit %d/%d): disk full?\n", e3, e4); return 5; }
    printf("pairs %llu kept %llu (%.3f%%) minutes %.1f\n", (unsigned long long)n, (unsigned long long)kept,
           n ? 100.0 * kept / n : 0.0, difftime(time(NULL), t0) / 60.0);
    return 0;
}

/* cover: per FASTA record, how many of its k-mers are in the kset (bait capturability of a region) */
typedef struct { kset_t *s; } cctx;
static void cover_one(const char *hdr, const char *seq, size_t len, void *ud) {
    cctx *c = ud; uint64_t fw = 0, rv = 0, n = 0, hit = 0; int l = 0;
    for (size_t i = 0; i < len; i++) {
        int b = code[(unsigned char)seq[i]];
        if (b < 0) { l = 0; fw = rv = 0; continue; }
        fw = ((fw << 2) | b) & KMASK; rv = (rv >> 2) | ((uint64_t)(3 - b) << (2 * K - 2));
        if (++l >= K) { uint64_t cm = fw < rv ? fw : rv; n++; if (ks_find(c->s, cm) >= 0) hit++; }
    }
    char name[512]; size_t j = strcspn(hdr, " \t|"); if (j > 511) j = 511; memcpy(name, hdr, j); name[j] = 0;
    printf("%s\t%llu\t%llu\n", name, (unsigned long long)n, (unsigned long long)hit);
}

int main(int argc, char **argv) {
    init_code();
    if (argc >= 6 && !strcmp(argv[1], "build")) return do_build(argv[2], argv[3], argv[4], atoi(argv[5]));
    if (argc >= 6 && !strcmp(argv[1], "grab")) return do_grab(argv[2], argv[3], argv[4], argv[5], argc > 6 ? atoi(argv[6]) : 8);
    if (argc >= 4 && !strcmp(argv[1], "cover")) { kset_t s; load_kset(argv[2], &s); cctx c = {&s}; fasta_each(argv[3], cover_one, &c); return 0; }
    if (argc >= 3 && !strcmp(argv[1], "stats")) { kset_t s; load_kset(argv[2], &s); printf("%llu k-mers\n", (unsigned long long)s.n); return 0; }
    fprintf(stderr, "usage: bait build <targets.fa> <ref.fa> <out.kset> <default_max>\n"
                    "       bait grab <in.kset> <R1> <R2> <out_prefix> [stride]\n");
    return 1;
}
