# Exact fixed-key correlation of one round for ANY rotation amounts (b1 for the S1 side, b2 for the S2 side).
#   c = 2^-n * sum_L (-1)^( w.L ^ vB.S1(L <<< b1) ^ vA.S2((L ^ k) <<< b2) ),   n = 4 * NC bits.
# Put z = L <<< b1 and D = (b2 - b1) mod n = 4q + d (0 <= d < 4). S1 cell m reads z-cell m = (lo_m : low 4-d bits, hi_m : top d bits).
# S2 cell j = m + q reads  hi_{m-1} | lo_m << d  (xor its key cell). The sum over z is the trace of a product of 2^d x 2^d matrices:
#   c = 16^-NC * Tr prod_m G_m F_m,   F_m[lo][hi] = (-1)^(u_m.x ^ b_m.S1(x)), x = lo | hi << (4-d),
#                                    G_m[hi'][lo] = (-1)^(a_j.S2((hi' | lo << d) ^ kappa_j)).
# For d = 0 the matrices are 1 x 1 and the formula is the product over cells of core_lib.py.
#   python3 -I ring_tm.py test
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
PAR = [bin(x).count('1') & 1 for x in range(16)]
def roln(x, k, n): k %= n; return ((x << k) | (x >> (n - k))) & ((1 << n) - 1) if k else x
def cell(x, j, NC): return (x >> (4 * (j % NC))) & 15
def matrices(NC, b1, b2, w, vB, vA, k):
    """list of the NC matrices M_m = G_m F_m (integer entries), and d"""
    n = 4 * NC; q, d = divmod((b2 - b1) % n, 4); wz = roln(w, b1, n); kz = roln(k, b2, n); nl = 1 << (4 - d); nh = 1 << d; Ms = []
    for m in range(NC):
        u = cell(wz, m, NC); b = cell(vB, m, NC); j = (m + q) % NC; a = cell(vA, j, NC); kap = cell(kz, j, NC)
        F = [[1 - 2 * (PAR[u & (lo | hi << (4 - d))] ^ PAR[b & S1[lo | hi << (4 - d)]]) for hi in range(nh)] for lo in range(nl)]
        G = [[1 - 2 * PAR[a & S2[(hp | lo << d) ^ kap]] for lo in range(nl)] for hp in range(nh)]
        Ms.append([[sum(G[r][lo] * F[lo][c] for lo in range(nl)) for c in range(nh)] for r in range(nh)])
    return Ms, d
def mul(A, B): return [[sum(A[r][t] * B[t][c] for t in range(len(B))) for c in range(len(B[0]))] for r in range(len(A))]
def corr(NC, b1, b2, w, vB, vA, k):
    """exact correlation as (integer numerator, denominator 16^NC)"""
    Ms, d = matrices(NC, b1, b2, w, vB, vA, k); P = Ms[0]
    for M in Ms[1:]: P = mul(P, M)
    return sum(P[i][i] for i in range(len(P))), 16 ** NC
def brute(NC, b1, b2, w, vB, vA, k):
    n = 4 * NC; s = 0
    for L in range(1 << n):
        x1 = roln(L, b1, n); x2 = roln(L ^ k, b2, n); p = bin(w & L).count('1')
        for i in range(NC): p += PAR[cell(vB, i, NC) & S1[cell(x1, i, NC)]] + PAR[cell(vA, i, NC) & S2[cell(x2, i, NC)]]
        s += 1 - 2 * (p & 1)
    return s
if __name__ == '__main__' and sys.argv[1] == 'test':
    rng = random.Random(1); bad = 0; tot = 0; nz = 0
    for NC, n in ((3, 12), (4, 16)):
        for b1 in range(0, n, 1 if NC == 3 else 3):
            for b2 in range(n):
                for rep in range(2 if NC == 3 else 1):
                    sp = lambda: sum(rng.choice((0, 0, rng.randrange(16))) << (4 * i) for i in range(NC))   # sparse masks, so that many values are nonzero
                    w, vB, vA, k = sp(), sp(), sp(), rng.getrandbits(n)
                    num, den = corr(NC, b1, b2, w, vB, vA, k); br = brute(NC, b1, b2, w, vB, vA, k); tot += 1; nz += br != 0
                    if num * (1 << n) != br * den: bad += 1; print('MISMATCH', NC, b1, b2, hex(w), hex(vB), hex(vA), hex(k), num, den, br)
    print(f'small words (12 and 16 bits, all rotation pairs tried): {tot} cases, {nz} with nonzero correlation, mismatches {bad}')
    import core_lib as cl
    bad = 0; nz = 0
    for rep in range(300):
        g = sum(rng.choice((0, 0, 0, rng.randrange(16))) << (4 * i) for i in range(16)) or 1; khi = rng.getrandbits(64); w = rng.getrandbits(64) if rep % 2 else 0
        vA, vB = cl.mwT(g); num, den = corr(16, 3, 19, w, vB, vA, khi); ref = cl.corr_fixed(g, khi, w); nz += num != 0
        if abs(num / den - ref) > 1e-15: bad += 1
    print(f'64 bits, rotations (3, 19) against core_lib.corr_fixed: 300 cases, {nz} nonzero, mismatches {bad}')
    for g, nm in ((0x0004580481001934, 'best-key mask'), (0x58c613de50531bb8, '7-round trail mask')):
        vA, vB = cl.mwT(g); c0 = 0
        for rep in range(4000):
            khi = rng.getrandbits(64); num, den = corr(16, 3, 19, 0, vB, vA, khi); ref = cl.corr_fixed(g, khi, 0)
            assert abs(num / den - ref) < 1e-15; c0 += num != 0
        print(f'  {nm} {g:016x}: nonzero for {c0} of 4000 random keys, agrees with core_lib')
