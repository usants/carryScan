/* kcount: count occurrences of a fixed list of 31-mers (both strands) in FASTA or FASTQ read from stdin.
   usage: kcount kmers.txt fasta|fastq < input > counts.tsv
          kcount kmers.txt grab < reads.fastq > hits.txt   (prints each read sequence that contains any listed k-mer)
   kmers.txt: one 31-base sequence per line (ACGT only). Output: the same lines with a tab and the count,
   in input order; a k-mer and its reverse complement are the same key. Bases other than ACGT reset the window. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define K 31
static const uint64_t MASK = (1ULL << (2 * K)) - 1;
static int8_t code[256];

static uint64_t *keys; static uint64_t *cnt; static uint64_t hmask;

static inline uint64_t mix(uint64_t x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; return x; }
static inline int64_t find(uint64_t k) {
  uint64_t i = mix(k) & hmask;
  while (keys[i]) { if (keys[i] == k + 1) return (int64_t)i; i = (i + 1) & hmask; }
  return -1;
}
static uint64_t canon_of(const char *s) {
  uint64_t f = 0, r = 0;
  for (int i = 0; i < K; i++) {
    int b = code[(unsigned char)s[i]]; if (b < 0) return UINT64_MAX;
    f = (f << 2) | (uint64_t)b; r = (r >> 2) | ((uint64_t)(3 - b) << (2 * (K - 1)));
  }
  return f < r ? f : r;
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: kcount kmers.txt fasta|fastq < input\n"); return 2; }
  memset(code, -1, sizeof code);
  code['A'] = code['a'] = 0; code['C'] = code['c'] = 1; code['G'] = code['g'] = 2; code['T'] = code['t'] = 3;
  int grab = strcmp(argv[2], "grab") == 0;
  int fastq = grab || strcmp(argv[2], "fastq") == 0;
  FILE *kf = fopen(argv[1], "r"); if (!kf) { perror(argv[1]); return 2; }
  size_t cap = 1024, n = 0; char **list = malloc(cap * sizeof *list); char line[256];
  while (fgets(line, sizeof line, kf)) {
    size_t l = strcspn(line, "\r\n"); line[l] = 0; if (l != K) continue;
    if (n == cap) { cap *= 2; list = realloc(list, cap * sizeof *list); }
    list[n++] = strdup(line);
  }
  fclose(kf);
  uint64_t size = 1; while (size < 4 * (uint64_t)n + 16) size <<= 1;
  hmask = size - 1; keys = calloc(size, 8); cnt = calloc(size, 8);
  uint64_t *slot = malloc(n * 8);
  for (size_t i = 0; i < n; i++) {
    uint64_t c = canon_of(list[i]);
    if (c == UINT64_MAX) { slot[i] = UINT64_MAX; continue; }
    int64_t j = find(c);
    if (j < 0) { uint64_t h = mix(c) & hmask; while (keys[h]) h = (h + 1) & hmask; keys[h] = c + 1; j = (int64_t)h; }
    slot[i] = (uint64_t)j;
  }
  size_t bcap = 1 << 20; char *buf = malloc(bcap); ssize_t len; uint64_t lineno = 0;
  uint64_t f = 0, r = 0; int have = 0;
  while ((len = getline(&buf, &bcap, stdin)) > 0) {
    int isseq;
    if (fastq) { isseq = (lineno % 4) == 1; lineno++; if (isseq) { f = r = 0; have = 0; } }
    else { isseq = buf[0] != '>'; if (!isseq) { f = r = 0; have = 0; } }
    if (!isseq) continue;
    for (ssize_t p = 0; p < len; p++) {
      int b = code[(unsigned char)buf[p]];
      if (b < 0) { if (buf[p] == '\n' || buf[p] == '\r') continue; f = r = 0; have = 0; continue; }
      f = ((f << 2) | (uint64_t)b) & MASK; r = (r >> 2) | ((uint64_t)(3 - b) << (2 * (K - 1)));
      if (++have >= K) {
        uint64_t c = f < r ? f : r; uint64_t i = mix(c) & hmask;
        int hit = 0;
        while (keys[i]) { if (keys[i] == c + 1) { cnt[i]++; hit = 1; break; } i = (i + 1) & hmask; }
        if (grab && hit) { fwrite(buf, 1, (size_t)len, stdout); break; }
      }
    }
  }
  if (grab) return 0;
  for (size_t i = 0; i < n; i++) printf("%s\t%llu\n", list[i], slot[i] == UINT64_MAX ? 0ULL : (unsigned long long)cnt[slot[i]]);
  return 0;
}
