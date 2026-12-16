// Key recovery on R = 1 + (R-1) rounds of LLBC-128 (figures' MixWord order), chosen plaintexts, independent round keys.
// Statistic for a guess k of the key nibbles of round 0 (k_m = nibble m of rotl19(khi_0), guessed groups only):
//   sum over data of (-1)^( alpha.(P_R ^ C_R) ^ sum_m [ a_m.S2(x_m ^ k_m) ^ b_m.S1(x_m) ] ),  x_m = nibble m of X = rotl19(P_L).
// X is random on the bits of xmask and 0 elsewhere (the other active groups are fixed, so their term is a constant sign).
//   llbc_kr <jobs file> <results file> <threads>
//   job line: tag R log2N seed alpha xmask ng  m_1 a_1 b_1 ... m_ng a_ng b_ng  khi0 klo0 khi1 klo1 ...   (hex except R, log2N, seed, ng, m)
//   appends:  tag R log2N alpha true_idx stat_true/N keys_with_larger_|stat| keys_with_equal_|stat| best_other_|stat|/N top8(idx:stat/N) seconds
//   idx = sum_j k_{m_j} << 4j
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static const uint8_t S1[16] = {0x4,0x7,0x5,0x1,0xC,0xB,0xD,0x8,0xE,0xF,0x6,0x3,0xA,0x9,0x2,0x0};
static const uint8_t S2[16] = {0xE,0xC,0x8,0x4,0xB,0xD,0x1,0x5,0xF,0x3,0xA,0x2,0x9,0x7,0x0,0x6};
static uint8_t T1[256], T2[256];
static int SWAP = 0;   // LLBC_ORDER=code: ML = S1 output (Algorithm 1 / designers' code of 2026-11-21); default: ML = S2 output (figures)
#define MAXR 32
#define MAXG 6

static inline uint64_t rol(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t sl(uint64_t x, const uint8_t *T) {
    uint64_t y = 0;
    for (int i = 0; i < 8; i++) y |= (uint64_t)T[(x >> (8 * i)) & 255] << (8 * i);
    return y;
}
static inline uint64_t mw(uint64_t a, uint64_t b) {
    uint64_t x15 = b ^ a, x13 = rol(x15, 3) ^ a, x14 = x15 ^ rol(x13, 19), x20 = rol(x14, 3) ^ x13, x22 = x14 ^ rol(x20, 19);
    return x22 ^ x20;
}
static inline void enc(uint64_t *L, uint64_t *R, int rounds, const uint64_t *khi, const uint64_t *klo) {
    uint64_t l = *L, r = *R;
    for (int i = 0; i < rounds; i++) {
        uint64_t t = l ^ khi[i];
        uint64_t s2 = sl(rol(t, 19), T2), s1 = sl(rol(l, 3), T1);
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
    for (int i = 0; i < 256; i++) { T1[i] = S1[i & 15] | (S1[i >> 4] << 4); T2[i] = S2[i & 15] | (S2[i >> 4] << 4); }
    if (argc != 4) { fprintf(stderr, "usage\n"); return 2; }
    FILE *f = fopen(argv[1], "r"); if (!f) { perror("jobs"); return 1; }
    int threads = atoi(argv[3]); omp_set_num_threads(threads);
    char line[8192];
    while (fgets(line, sizeof line, f)) {
        char *tok[16 + 3 * MAXG + 2 * MAXR]; int n = 0;
        for (char *p = strtok(line, " \t\r\n"); p && n < 16 + 3 * MAXG + 2 * MAXR; p = strtok(0, " \t\r\n")) tok[n++] = p;
        if (n < 7 || tok[0][0] == '#') continue;
        int R = atoi(tok[1]), lg = atoi(tok[2]); uint64_t seed = strtoull(tok[3], 0, 10), alpha = strtoull(tok[4], 0, 16), xmask = strtoull(tok[5], 0, 16);
        int ng = atoi(tok[6]);
        if (R > MAXR || ng < 1 || ng > MAXG || n < 7 + 3 * ng + 2 * R) { fprintf(stderr, "bad job line %s\n", tok[0]); continue; }
        int gm[MAXG], ga[MAXG], gb[MAXG];
        for (int j = 0; j < ng; j++) { gm[j] = atoi(tok[7 + 3 * j]); ga[j] = (int)strtol(tok[8 + 3 * j], 0, 16); gb[j] = (int)strtol(tok[9 + 3 * j], 0, 16); }
        uint64_t khi[MAXR], klo[MAXR];
        for (int i = 0; i < R; i++) { khi[i] = strtoull(tok[7 + 3 * ng + 2 * i], 0, 16); klo[i] = strtoull(tok[8 + 3 * ng + 2 * i], 0, 16); }
        size_t sz = (size_t)1 << (4 * ng);
        uint64_t N = 1ULL << lg, per = N / threads; N = per * threads;
        double *st = calloc(sz, sizeof(double)), *tmp = malloc(sz * sizeof(double));
        double t0 = omp_get_wtime();
        #pragma omp parallel
        {
            int32_t *T = calloc(sz, sizeof(int32_t));
            uint64_t s = seed * 0x100000001B3ULL + 0x1234567ULL * (omp_get_thread_num() + 1);
            for (uint64_t i = 0; i < per; i++) {
                uint64_t X = sm64(&s) & xmask, PR = sm64(&s), L = rol(X, 45), Rr = PR;
                enc(&L, &Rr, R, khi, klo);
                size_t idx = 0;
                for (int j = 0; j < ng; j++) idx |= (size_t)((X >> (4 * gm[j])) & 15) << (4 * j);
                T[idx] += 1 - 2 * __builtin_parityll(alpha & (PR ^ Rr));
            }
            #pragma omp critical
            for (size_t i = 0; i < sz; i++) st[i] += T[i];
            free(T);
        }
        for (int j = 0; j < ng; j++) {        // axis j: x_j -> k_j
            int M[16][16];
            for (int k = 0; k < 16; k++) for (int x = 0; x < 16; x++)
                M[k][x] = 1 - 2 * (__builtin_parity(ga[j] & S2[x ^ k]) ^ __builtin_parity(gb[j] & S1[x]));
            size_t step = (size_t)1 << (4 * j);
            #pragma omp parallel for
            for (size_t base = 0; base < sz; base++) {
                if ((base >> (4 * j)) & 15) continue;
                double v[16];
                for (int x = 0; x < 16; x++) v[x] = st[base + x * step];
                for (int k = 0; k < 16; k++) { double a = 0; for (int x = 0; x < 16; x++) a += M[k][x] * v[x]; tmp[base + k * step] = a; }
            }
            double *sw = st; st = tmp; tmp = sw;
        }
        uint64_t X0 = rol(khi[0], 19); size_t tidx = 0;
        for (int j = 0; j < ng; j++) tidx |= (size_t)((X0 >> (4 * gm[j])) & 15) << (4 * j);
        double at = fabs(st[tidx]), bo = 0; uint64_t larger = 0, equal = 0;
        for (size_t i = 0; i < sz; i++) { double a = fabs(st[i]); if (a > at) larger++; else if (a == at) equal++; else if (a > bo) bo = a; }
        FILE *o = fopen(argv[2], "a"); if (!o) { perror("results"); return 1; }
        fprintf(o, "%s\t%d\t%.6f\t%016llx\t%0*zx\t%.6e\t%llu\t%llu\t%.6e\t", tok[0], R, log2((double)N), (unsigned long long)alpha, ng, tidx,
                st[tidx] / (double)N, (unsigned long long)larger, (unsigned long long)equal, bo / (double)N);
        for (int t = 0; t < 8; t++) {
            size_t bi = 0; double bv = -1;
            for (size_t i = 0; i < sz; i++) if (fabs(st[i]) > bv) { bv = fabs(st[i]); bi = i; }
            fprintf(o, "%0*zx:%.3e ", ng, bi, st[bi] / (double)N); st[bi] = 0;
        }
        fprintf(o, "\t%.1f\n", omp_get_wtime() - t0);
        fclose(o); free(st); free(tmp);
    }
    return 0;
}
