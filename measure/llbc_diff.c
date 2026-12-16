// Number of right pairs of a differential of LLBC-128 (figures' MixWord order) for fixed, independent round keys.
//   llbc_diff <R> <log2 pairs> <keys> <seed> <dL_in> <dR_in> <dL_out> <dR_out> <threads>
// For each of <keys> random key sets: prints the number of pairs (P, P ^ d_in) with C ^ C' = d_out.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>
static const uint8_t S1[16] = {0x4,0x7,0x5,0x1,0xC,0xB,0xD,0x8,0xE,0xF,0x6,0x3,0xA,0x9,0x2,0x0};
static const uint8_t S2[16] = {0xE,0xC,0x8,0x4,0xB,0xD,0x1,0x5,0xF,0x3,0xA,0x2,0x9,0x7,0x0,0x6};
static uint8_t T1[256], T2[256];
static inline uint64_t rol(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t sl(uint64_t x, const uint8_t *T) { uint64_t y = 0; for (int i = 0; i < 8; i++) y |= (uint64_t)T[(x >> (8 * i)) & 255] << (8 * i); return y; }
static inline uint64_t mw(uint64_t a, uint64_t b) {
    uint64_t x15 = b ^ a, x13 = rol(x15, 3) ^ a, x14 = x15 ^ rol(x13, 19), x20 = rol(x14, 3) ^ x13, x22 = x14 ^ rol(x20, 19);
    return x22 ^ x20;
}
static inline void enc(uint64_t *L, uint64_t *R, int rounds, const uint64_t *khi, const uint64_t *klo) {
    uint64_t l = *L, r = *R;
    for (int i = 0; i < rounds; i++) { uint64_t t = l ^ khi[i]; uint64_t nl = mw(sl(rol(t, 19), T2), sl(rol(l, 3), T1)) ^ r ^ klo[i]; r = t; l = nl; }
    *L = l; *R = r;
}
static inline uint64_t sm64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
int main(int argc, char **argv) {
    if (argc != 10) { fprintf(stderr, "usage\n"); return 2; }
    for (int i = 0; i < 256; i++) { T1[i] = S1[i & 15] | (S1[i >> 4] << 4); T2[i] = S2[i & 15] | (S2[i >> 4] << 4); }
    int R = atoi(argv[1]), lg = atoi(argv[2]), keys = atoi(argv[3]); uint64_t seed = strtoull(argv[4], 0, 10);
    uint64_t dLi = strtoull(argv[5], 0, 16), dRi = strtoull(argv[6], 0, 16), dLo = strtoull(argv[7], 0, 16), dRo = strtoull(argv[8], 0, 16);
    int threads = atoi(argv[9]); omp_set_num_threads(threads);
    uint64_t ks = seed, per = (1ULL << lg) / threads;
    for (int k = 0; k < keys; k++) {
        uint64_t khi[32], klo[32], cnt = 0;
        for (int i = 0; i < R; i++) { khi[i] = sm64(&ks); klo[i] = sm64(&ks); }
        #pragma omp parallel reduction(+:cnt)
        {
            uint64_t s = (seed + 1000 * (k + 1)) * 0x100000001B3ULL + 0x1234567ULL * (omp_get_thread_num() + 1);
            for (uint64_t i = 0; i < per; i++) {
                uint64_t L = sm64(&s), Rr = sm64(&s), L2 = L ^ dLi, R2 = Rr ^ dRi;
                enc(&L, &Rr, R, khi, klo); enc(&L2, &R2, R, khi, klo);
                cnt += ((L ^ L2) == dLo) & ((Rr ^ R2) == dRo);
            }
        }
        printf("key %d\tpairs 2^%.2f\tright pairs %llu\n", k, __builtin_log2((double)(per * threads)), (unsigned long long)cnt);
        fflush(stdout);
    }
    return 0;
}
