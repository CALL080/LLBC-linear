// Correlation of alpha.P_L ^ alpha.C_R over R rounds of LLBC-128 (figures' MixWord order: ML = S2 output),
// with independent round keys. Random plaintexts (splitmix64), OpenMP.
//   llbc_lin tv <R> <PL> <PR> <khi0> <klo0> ...        -> prints the ciphertext (cross-check with the Python reference)
//   llbc_lin run <jobs file> <results file> <threads>  -> one job per line:
//        tag R log2N seed alpha khi0 klo0 khi1 klo1 ...   (hex without 0x, except R, log2N, seed)
//     appends: tag R log2N seed alpha ones corr seconds
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>

static const uint8_t S1[16] = {0x4,0x7,0x5,0x1,0xC,0xB,0xD,0x8,0xE,0xF,0x6,0x3,0xA,0x9,0x2,0x0};
static const uint8_t S2[16] = {0xE,0xC,0x8,0x4,0xB,0xD,0x1,0x5,0xF,0x3,0xA,0x2,0x9,0x7,0x0,0x6};
static uint8_t T1[256], T2[256];
static int SWAP = 0;   // LLBC_ORDER=code: ML = S1 output (Algorithm 1 / designers' code of 2026-11-21); default: ML = S2 output (figures)
#define MAXR 32

static int B1 = 3, B2 = 19;   // rotation amounts, from LLBC_B1 / LLBC_B2 (general version of llbc_lin.c)
static inline uint64_t rol(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t sl(uint64_t x, const uint8_t *T) {
    uint64_t y = 0;
    for (int i = 0; i < 8; i++) y |= (uint64_t)T[(x >> (8 * i)) & 255] << (8 * i);
    return y;
}
static inline uint64_t mw(uint64_t a, uint64_t b) {   // MixWord(a = ML, b = MR), rotations 3, 19, 3, 19
    uint64_t x15 = b ^ a, x13 = rol(x15, B1) ^ a, x14 = x15 ^ rol(x13, B2), x20 = rol(x14, B1) ^ x13, x22 = x14 ^ rol(x20, B2);
    return x22 ^ x20;
}
static inline void enc(uint64_t *L, uint64_t *R, int rounds, const uint64_t *khi, const uint64_t *klo) {
    uint64_t l = *L, r = *R;
    for (int i = 0; i < rounds; i++) {
        uint64_t t = l ^ khi[i];
        uint64_t s2 = sl(rol(t, B2), T2), s1 = sl(rol(l, B1), T1);
        uint64_t nl = (SWAP ? mw(s1, s2) : mw(s2, s1)) ^ r ^ klo[i];
        r = t; l = nl;
    }
    *L = l; *R = r;
}
static inline uint64_t sm64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

int main(int argc, char **argv) {
    { const char *e = getenv("LLBC_ORDER"); SWAP = e && !strcmp(e, "code"); }
{ const char *e = getenv("LLBC_B1"); if (e) B1 = atoi(e); e = getenv("LLBC_B2"); if (e) B2 = atoi(e); fprintf(stderr, "rotations (%d, %d)\n", B1, B2); }
    for (int i = 0; i < 256; i++) { T1[i] = S1[i & 15] | (S1[i >> 4] << 4); T2[i] = S2[i & 15] | (S2[i >> 4] << 4); }
    if (argc >= 5 && !strcmp(argv[1], "tv")) {
        int R = atoi(argv[2]); uint64_t L = strtoull(argv[3], 0, 16), Rr = strtoull(argv[4], 0, 16), khi[MAXR], klo[MAXR];
        if (R > MAXR || argc < 5 + 2 * R) return 2;
        for (int i = 0; i < R; i++) { khi[i] = strtoull(argv[5 + 2 * i], 0, 16); klo[i] = strtoull(argv[6 + 2 * i], 0, 16); }
        enc(&L, &Rr, R, khi, klo);
        printf("%016llx %016llx\n", (unsigned long long)L, (unsigned long long)Rr);
        return 0;
    }
    if (argc != 5 || strcmp(argv[1], "run")) { fprintf(stderr, "usage\n"); return 2; }
    FILE *f = fopen(argv[2], "r"); if (!f) { perror("jobs"); return 1; }
    int threads = atoi(argv[4]); omp_set_num_threads(threads);
    char line[8192];
    while (fgets(line, sizeof line, f)) {
        char *tok[8 + 2 * MAXR]; int n = 0;
        for (char *p = strtok(line, " \t\r\n"); p && n < 8 + 2 * MAXR; p = strtok(0, " \t\r\n")) tok[n++] = p;
        if (n < 5 || tok[0][0] == '#') continue;
        int R = atoi(tok[1]), lg = atoi(tok[2]); uint64_t seed = strtoull(tok[3], 0, 10), alpha = strtoull(tok[4], 0, 16);
        if (R > MAXR || n < 5 + 2 * R) { fprintf(stderr, "bad job line %s\n", tok[0]); continue; }
        uint64_t khi[MAXR], klo[MAXR];
        for (int i = 0; i < R; i++) { khi[i] = strtoull(tok[5 + 2 * i], 0, 16); klo[i] = strtoull(tok[6 + 2 * i], 0, 16); }
        uint64_t N = 1ULL << lg, per = N / threads, ones = 0; N = per * threads;
        double t0 = omp_get_wtime();
        #pragma omp parallel reduction(+:ones)
        {
            uint64_t s = seed * 0x100000001B3ULL + 0x1234567ULL * (omp_get_thread_num() + 1), c = 0;
            for (uint64_t i = 0; i < per; i++) {
                uint64_t L = sm64(&s), Rr = sm64(&s), L0 = L;
                enc(&L, &Rr, R, khi, klo);
                c += __builtin_parityll(alpha & (L0 ^ Rr));
            }
            ones += c;
        }
        double corr = 1.0 - 2.0 * (double)ones / (double)N;
        FILE *o = fopen(argv[3], "a"); if (!o) { perror("results"); return 1; }
        fprintf(o, "%s\t%d\t%.6f\t%llu\t%016llx\t%llu\t%.6e\t%.1f\n", tok[0], R, __builtin_log2((double)N), (unsigned long long)seed,
                (unsigned long long)alpha, (unsigned long long)ones, corr, omp_get_wtime() - t0);
        fclose(o);
    }
    return 0;
}
