// Fast measurements for LLBC-128 with general rotation amounts (LLBC_B1, LLBC_B2; default 3, 19), independent round keys.
// Four blocks at a time with AVX2 (S-box layers by byte shuffles), random data from a vectorised xoshiro256++.
// MixWord order as in the figures (ML = S2 output); LLBC_ORDER=code swaps the inputs.
//   llbc_fast selftest                                   -> vector code against the scalar code of llbc_lin_g.c
//   llbc_fast tv <R> <PL> <PR> <khi0> <klo0> ...         -> ciphertext (scalar code)
//   llbc_fast lin <jobs> <results> <threads>             -> correlation of alpha.P_L ^ alpha.C_R; job line:
//        tag R log2N seed alpha khi0 klo0 khi1 klo1 ...          appends: tag R log2N seed alpha ones corr seconds
//   llbc_fast kr <jobs> <results> <threads>              -> one-sided key recovery, round 0 guessed, approximation on rounds 1..R-1; job line:
//        tag R log2N seed alpha gmask fixmask khi0 klo0 ...
//      y = P_L <<< b2. gmask: nibbles of y of the guessed S2 cells; fixmask: bits of y fixed to 0 (chosen plaintexts; 0 = known plaintexts).
//      statistic(kappa) = sum (-1)^( alpha.(P_R ^ C_R) ^ vB.S1(P_L <<< b1) ^ vA.S2(y ^ kappa) ), evaluated for all kappa on the guessed cells.
//      appends: tag R log2N bits true_idx rank stat_true/N best_idx stat_best/N second_abs/N seconds
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <immintrin.h>

static const uint8_t S1[16] = {0x4,0x7,0x5,0x1,0xC,0xB,0xD,0x8,0xE,0xF,0x6,0x3,0xA,0x9,0x2,0x0};
static const uint8_t S2[16] = {0xE,0xC,0x8,0x4,0xB,0xD,0x1,0x5,0xF,0x3,0xA,0x2,0x9,0x7,0x0,0x6};
static uint8_t T1[256], T2[256];
static int SWAP = 0, B1 = 3, B2 = 19;
#define MAXR 32

static inline uint64_t rol(uint64_t x, int k) { k &= 63; return k ? (x << k) | (x >> (64 - k)) : x; }
static inline uint64_t sl(uint64_t x, const uint8_t *T) {
    uint64_t y = 0;
    for (int i = 0; i < 8; i++) y |= (uint64_t)T[(x >> (8 * i)) & 255] << (8 * i);
    return y;
}
static inline uint64_t mw(uint64_t a, uint64_t b) {
    uint64_t x15 = b ^ a, x13 = rol(x15, B1) ^ a, x14 = x15 ^ rol(x13, B2), x20 = rol(x14, B1) ^ x13, x22 = x14 ^ rol(x20, B2);
    return x22 ^ x20;
}
static void enc(uint64_t *L, uint64_t *R, int rounds, const uint64_t *khi, const uint64_t *klo) {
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

// ---- vector code
static __m256i VT1lo, VT1hi, VT2lo, VT2hi, VM0F;
static __m128i C1, C1r, C2, C2r;
#define X(a, b) _mm256_xor_si256(a, b)
static inline __m256i vrol1(__m256i x) { return _mm256_or_si256(_mm256_sll_epi64(x, C1), _mm256_srl_epi64(x, C1r)); }
static inline __m256i vrol2(__m256i x) { return _mm256_or_si256(_mm256_sll_epi64(x, C2), _mm256_srl_epi64(x, C2r)); }
static inline __m256i vror2(__m256i x) { return _mm256_or_si256(_mm256_srl_epi64(x, C2), _mm256_sll_epi64(x, C2r)); }
static inline __m256i vsl(__m256i x, __m256i tlo, __m256i thi) {
    __m256i lo = _mm256_and_si256(x, VM0F), hi = _mm256_and_si256(_mm256_srli_epi64(x, 4), VM0F);
    return _mm256_or_si256(_mm256_shuffle_epi8(tlo, lo), _mm256_shuffle_epi8(thi, hi));
}
static inline __m256i vmw(__m256i a, __m256i b) {
    __m256i x15 = X(b, a), x13 = X(vrol1(x15), a), x14 = X(x15, vrol2(x13)), x20 = X(vrol1(x14), x13), x22 = X(x14, vrol2(x20));
    return X(x22, x20);
}
static inline void venc(__m256i *L, __m256i *R, int rounds, const __m256i *khi, const __m256i *klo, __m256i *s1first) {
    __m256i l = *L, r = *R;
    for (int i = 0; i < rounds; i++) {
        __m256i t = X(l, khi[i]);
        __m256i s2 = vsl(vrol2(t), VT2lo, VT2hi), s1 = vsl(vrol1(l), VT1lo, VT1hi);
        if (i == 0 && s1first) *s1first = s1;
        __m256i nl = X(X(SWAP ? vmw(s1, s2) : vmw(s2, s1), r), klo[i]);
        r = t; l = nl;
    }
    *L = l; *R = r;
}
typedef struct { __m256i s0, s1, s2, s3; } vrng;
static inline __m256i vrotl(__m256i x, int k) { return _mm256_or_si256(_mm256_slli_epi64(x, k), _mm256_srli_epi64(x, 64 - k)); }
static inline __m256i vnext(vrng *g) {   // xoshiro256++, four independent streams
    __m256i res = _mm256_add_epi64(vrotl(_mm256_add_epi64(g->s0, g->s3), 23), g->s0), t = _mm256_slli_epi64(g->s1, 17);
    g->s2 = X(g->s2, g->s0); g->s3 = X(g->s3, g->s1); g->s1 = X(g->s1, g->s2); g->s0 = X(g->s0, g->s3); g->s2 = X(g->s2, t); g->s3 = vrotl(g->s3, 45);
    return res;
}
static void vseed(vrng *g, uint64_t seed, int thread) {
    uint64_t s = seed * 0x100000001B3ULL + 0x1234567ULL * (uint64_t)(thread + 1), v[16];
    for (int i = 0; i < 16; i++) v[i] = sm64(&s);
    g->s0 = _mm256_loadu_si256((const __m256i *)v); g->s1 = _mm256_loadu_si256((const __m256i *)(v + 4));
    g->s2 = _mm256_loadu_si256((const __m256i *)(v + 8)); g->s3 = _mm256_loadu_si256((const __m256i *)(v + 12));
}
static void setup(void) {
    const char *e = getenv("LLBC_ORDER"); SWAP = e && !strcmp(e, "code");
    e = getenv("LLBC_B1"); if (e) B1 = atoi(e);
    e = getenv("LLBC_B2"); if (e) B2 = atoi(e);
    fprintf(stderr, "rotations (%d, %d)\n", B1, B2);
    for (int i = 0; i < 256; i++) { T1[i] = S1[i & 15] | (S1[i >> 4] << 4); T2[i] = S2[i & 15] | (S2[i >> 4] << 4); }
    uint8_t a[32], b[32], c[32], d[32];
    for (int i = 0; i < 32; i++) { a[i] = S1[i & 15]; b[i] = S1[i & 15] << 4; c[i] = S2[i & 15]; d[i] = S2[i & 15] << 4; }
    VT1lo = _mm256_loadu_si256((const __m256i *)a); VT1hi = _mm256_loadu_si256((const __m256i *)b);
    VT2lo = _mm256_loadu_si256((const __m256i *)c); VT2hi = _mm256_loadu_si256((const __m256i *)d);
    VM0F = _mm256_set1_epi8(0x0f);
    C1 = _mm_cvtsi32_si128(B1); C1r = _mm_cvtsi32_si128(64 - B1); C2 = _mm_cvtsi32_si128(B2); C2r = _mm_cvtsi32_si128(64 - B2);
}
static uint64_t mwT_A(uint64_t g) { uint64_t v = 0; for (int i = 0; i < 64; i++) v |= (uint64_t)__builtin_parityll(g & (SWAP ? mw(0, 1ULL << i) : mw(1ULL << i, 0))) << i; return v; }   // mask on the S2 outputs
static uint64_t mwT_B(uint64_t g) { uint64_t v = 0; for (int i = 0; i < 64; i++) v |= (uint64_t)__builtin_parityll(g & (SWAP ? mw(1ULL << i, 0) : mw(0, 1ULL << i))) << i; return v; }   // mask on the S1 outputs

int main(int argc, char **argv) {
    setup();
    if (argc >= 2 && !strcmp(argv[1], "selftest")) {
        uint64_t s = 12345, bad = 0, n = 0;
        for (int R = 1; R <= 8; R++) for (int rep = 0; rep < 50000; rep++) {
            uint64_t khi[MAXR], klo[MAXR], L[4], Rr[4], oL[4], oR[4]; __m256i vkhi[MAXR], vklo[MAXR];
            for (int i = 0; i < R; i++) { khi[i] = sm64(&s); klo[i] = sm64(&s); vkhi[i] = _mm256_set1_epi64x((long long)khi[i]); vklo[i] = _mm256_set1_epi64x((long long)klo[i]); }
            for (int j = 0; j < 4; j++) { L[j] = sm64(&s); Rr[j] = sm64(&s); }
            __m256i vl = _mm256_loadu_si256((const __m256i *)L), vr = _mm256_loadu_si256((const __m256i *)Rr), s1f;
            venc(&vl, &vr, R, vkhi, vklo, &s1f);
            _mm256_storeu_si256((__m256i *)oL, vl); _mm256_storeu_si256((__m256i *)oR, vr);
            uint64_t f[4]; _mm256_storeu_si256((__m256i *)f, s1f);
            for (int j = 0; j < 4; j++) {
                uint64_t a = L[j], b = Rr[j]; uint64_t s1ref = sl(rol(a, B1), T1); enc(&a, &b, R, khi, klo); n++;
                if (a != oL[j] || b != oR[j] || f[j] != s1ref) bad++;
            }
        }
        printf("selftest rotations (%d, %d): %llu blocks, %llu mismatches\n", B1, B2, (unsigned long long)n, (unsigned long long)bad);
        return bad != 0;
    }
    if (argc >= 5 && !strcmp(argv[1], "tv")) {
        int R = atoi(argv[2]); uint64_t L = strtoull(argv[3], 0, 16), Rr = strtoull(argv[4], 0, 16), khi[MAXR], klo[MAXR];
        if (R > MAXR || argc < 5 + 2 * R) return 2;
        for (int i = 0; i < R; i++) { khi[i] = strtoull(argv[5 + 2 * i], 0, 16); klo[i] = strtoull(argv[6 + 2 * i], 0, 16); }
        enc(&L, &Rr, R, khi, klo);
        printf("%016llx %016llx\n", (unsigned long long)L, (unsigned long long)Rr);
        return 0;
    }
    int kr = argc == 5 && !strcmp(argv[1], "kr");
    if (argc != 5 || (strcmp(argv[1], "lin") && !kr)) { fprintf(stderr, "usage\n"); return 2; }
    FILE *f = fopen(argv[2], "r"); if (!f) { perror("jobs"); return 1; }
    int threads = atoi(argv[4]); omp_set_num_threads(threads);
    char line[8192]; int off = kr ? 7 : 5;
    while (fgets(line, sizeof line, f)) {
        char *tok[10 + 2 * MAXR]; int n = 0;
        for (char *p = strtok(line, " \t\r\n"); p && n < 10 + 2 * MAXR; p = strtok(0, " \t\r\n")) tok[n++] = p;
        if (n < off || tok[0][0] == '#') continue;
        int R = atoi(tok[1]), lg = atoi(tok[2]); uint64_t seed = strtoull(tok[3], 0, 10), alpha = strtoull(tok[4], 0, 16);
        if (R > MAXR || n < off + 2 * R) { fprintf(stderr, "bad job line %s\n", tok[0]); continue; }
        uint64_t khi[MAXR], klo[MAXR]; __m256i vkhi[MAXR], vklo[MAXR];
        for (int i = 0; i < R; i++) {
            khi[i] = strtoull(tok[off + 2 * i], 0, 16); klo[i] = strtoull(tok[off + 1 + 2 * i], 0, 16);
            vkhi[i] = _mm256_set1_epi64x((long long)khi[i]); vklo[i] = _mm256_set1_epi64x((long long)klo[i]);
        }
        uint64_t per4 = ((1ULL << lg) / threads) / 4, N = per4 * 4 * threads;
        __m256i valpha = _mm256_set1_epi64x((long long)alpha);
        double t0 = omp_get_wtime();
        if (!kr) {
            uint64_t ones = 0;
            #pragma omp parallel reduction(+:ones)
            {
                vrng g; vseed(&g, seed, omp_get_thread_num()); uint64_t c = 0, buf[4];
                for (uint64_t i = 0; i < per4; i++) {
                    __m256i L = vnext(&g), Rr = vnext(&g), L0 = L;
                    venc(&L, &Rr, R, vkhi, vklo, 0);
                    _mm256_storeu_si256((__m256i *)buf, _mm256_and_si256(valpha, X(L0, Rr)));
                    c += __builtin_parityll(buf[0]) + __builtin_parityll(buf[1]) + __builtin_parityll(buf[2]) + __builtin_parityll(buf[3]);
                }
                ones += c;
            }
            double corr = 1.0 - 2.0 * (double)ones / (double)N;
            FILE *o = fopen(argv[3], "a"); if (!o) { perror("results"); return 1; }
            fprintf(o, "%s\t%d\t%.6f\t%llu\t%016llx\t%llu\t%.6e\t%.1f\n", tok[0], R, log2((double)N), (unsigned long long)seed,
                    (unsigned long long)alpha, (unsigned long long)ones, corr, omp_get_wtime() - t0);
            fclose(o);
            continue;
        }
        uint64_t gmask = strtoull(tok[5], 0, 16), fixmask = strtoull(tok[6], 0, 16), vA = mwT_A(alpha), vB = mwT_B(alpha);
        int bits = __builtin_popcountll(gmask); size_t TS = (size_t)1 << bits; int shared = bits > 22;
        if (bits > 30 || (N >> bits) >= (1ULL << 30)) { fprintf(stderr, "table or data out of range in %s\n", tok[0]); continue; }
        int64_t *W = calloc(TS, sizeof(int64_t)); int32_t *SH = shared ? calloc(TS, sizeof(int32_t)) : 0;
        if (!W || (shared && !SH)) { fprintf(stderr, "no memory\n"); return 1; }
        __m256i vfix = _mm256_set1_epi64x((long long)fixmask), vvB = _mm256_set1_epi64x((long long)vB);
        #pragma omp parallel
        {
            vrng g; vseed(&g, seed, omp_get_thread_num()); uint64_t yb[4], xb[4];
            int32_t *T = shared ? SH : calloc(TS, sizeof(int32_t));
            for (uint64_t i = 0; i < per4; i++) {
                __m256i y = _mm256_andnot_si256(vfix, vnext(&g)), L = vror2(y), Rr = vnext(&g), R0 = Rr, s1f;
                venc(&L, &Rr, R, vkhi, vklo, &s1f);
                _mm256_storeu_si256((__m256i *)yb, y);
                _mm256_storeu_si256((__m256i *)xb, X(_mm256_and_si256(valpha, X(R0, Rr)), _mm256_and_si256(vvB, s1f)));
                for (int j = 0; j < 4; j++) {
                    uint64_t idx = _pext_u64(yb[j], gmask); int32_t sg = 1 - 2 * (int32_t)__builtin_parityll(xb[j]);
                    if (shared) __atomic_fetch_add(&T[idx], sg, __ATOMIC_RELAXED); else T[idx] += sg;
                }
            }
            if (!shared) {
                #pragma omp critical
                for (size_t i = 0; i < TS; i++) W[i] += T[i];
                free(T);
            }
        }
        if (shared) { for (size_t i = 0; i < TS; i++) W[i] = SH[i]; free(SH); }
        // convolution with the +-1 tables of the guessed cells, one cell at a time
        int cpos[16], nc = 0;
        for (int p = 0; p < 16; p++) if ((gmask >> (4 * p)) & 15) cpos[nc++] = p;
        for (int c = 0; c < nc; c++) {
            int a = (int)((vA >> (4 * cpos[c])) & 15), M[16][16]; size_t stride = (size_t)1 << (4 * c), blocks = TS / (16 * stride);
            for (int k = 0; k < 16; k++) for (int y = 0; y < 16; y++) M[k][y] = 1 - 2 * __builtin_parity(a & S2[y ^ k]);
            #pragma omp parallel for schedule(static)
            for (size_t hi = 0; hi < blocks; hi++) for (size_t lo = 0; lo < stride; lo++) {
                size_t base = hi * 16 * stride + lo; int64_t v[16], o[16];
                for (int y = 0; y < 16; y++) v[y] = W[base + y * stride];
                for (int k = 0; k < 16; k++) { int64_t s = 0; for (int y = 0; y < 16; y++) s += M[k][y] * v[y]; o[k] = s; }
                for (int k = 0; k < 16; k++) W[base + k * stride] = o[k];
            }
        }
        size_t tidx = (size_t)_pext_u64(rol(khi[0], B2), gmask), best = 0, rank = 1; int64_t st = W[tidx], ast = st < 0 ? -st : st, bestabs = -1, second = -1;
        for (size_t i = 0; i < TS; i++) {
            int64_t v = W[i] < 0 ? -W[i] : W[i];
            if (v > ast) rank++;
            if (v > bestabs) { second = bestabs; bestabs = v; best = i; } else if (v > second) second = v;
        }
        FILE *o = fopen(argv[3], "a"); if (!o) { perror("results"); return 1; }
        fprintf(o, "%s\t%d\t%.6f\t%d\t%zx\t%zu\t%.6e\t%zx\t%.6e\t%.6e\t%.1f\n", tok[0], R, log2((double)N), bits, tidx, rank, (double)st / (double)N,
                best, (double)W[best] / (double)N, (double)second / (double)N, omp_get_wtime() - t0);
        fclose(o); free(W);
    }
    return 0;
}
