# LLBC-128 (figures' MixWord order: ML = S2 output, MR = S1 output; rotations 3 / 19 everywhere).
# Exact fixed-key correlation of one round. rotl3 and rotl19 cut L on the same nibble grid (19 - 3 = 16), so
#   w.L ^ g.F_K(L)  =  sum over 16 groups m of  h_m(x_m, k_m),
#   x_m = nibble m of rotl19(L),  k_m = nibble m of rotl19(K_hi),
#   S2 reads x_m ^ k_m at nibble m (output mask a_m = nibble m of vA), S1 reads x_m at nibble m-4 (output mask b_m = nibble m-4 of vB),
#   input mask nibble u_m = nibble m of rotl19(w).  (vA, vB) = MixWord^T(g).
import math
S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
M64 = (1 << 64) - 1
def rol(x, k): k %= 64; return ((x << k) | (x >> (64 - k))) & M64 if k else x
def ror(x, k): return rol(x, 64 - k % 64)
PAR = [bin(x).count('1') & 1 for x in range(16)]
def par(x): return bin(x).count('1') & 1
def nib(x, j): return (x >> (4 * (j % 16))) & 15
def mixword(ML, MR, c=(3, 19, 3, 19)):
    m1 = MR ^ ML; m2 = rol(m1, c[0]) ^ ML; m3 = rol(m2, c[1]) ^ m1; m4 = rol(m3, c[2]) ^ m2; m5 = rol(m4, c[3]) ^ m3
    return m4 ^ m5
def sbox(x, T): return sum(T[(x >> (4 * i)) & 15] << (4 * i) for i in range(16))
import os
# LLBC_ORDER = 'fig' (default): ML = S2 output, as in the figures of the design paper.
# LLBC_ORDER = 'code': ML = S1 output, as in Algorithm 1 and the designers' implementation of 2026-11-21.
# khi is the effective key of the S2 side (K_{t+1} ^ RC_t in the cipher).
ORDER = os.environ.get('LLBC_ORDER', 'fig'); FIG = ORDER == 'fig'
def round_fn(L, R, khi, klo):
    T = L ^ khi; s2 = sbox(rol(T, 19), S2); s1 = sbox(rol(L, 3), S1)
    return (mixword(s2, s1) if FIG else mixword(s1, s2)) ^ R ^ klo, T
# COLA: columns of MixWord for the S2 output, COLB: for the S1 output
COLA = [mixword(1 << i, 0) if FIG else mixword(0, 1 << i) for i in range(64)]
COLB = [mixword(0, 1 << i) if FIG else mixword(1 << i, 0) for i in range(64)]
def mwT(g):
    """(vA, vB): masks on the S2 output (ML) and the S1 output (MR)"""
    return sum(par(g & COLA[i]) << i for i in range(64)), sum(par(g & COLB[i]) << i for i in range(64))
# C[u][a][b][k] = 16 * correlation of  u.x ^ a.S2(x ^ k) ^ b.S1(x)   (integer in -16..16)
C = [[[[sum(1 - 2 * (PAR[u & x] ^ PAR[a & S2[x ^ k]] ^ PAR[b & S1[x]]) for x in range(16)) for k in range(16)]
       for b in range(16)] for a in range(16)] for u in range(16)]
def groups(g, w=0):
    """per group m: (u_m, a_m, b_m)"""
    vA, vB = mwT(g); wu = rol(w, 19)
    return [(nib(wu, m), nib(vA, m), nib(vB, m - 4)) for m in range(16)]
def key_nibbles(khi): return [nib(rol(khi, 19), m) for m in range(16)]
def khi_from_nibbles(ks): return ror(sum(k << (4 * m) for m, k in enumerate(ks)), 19)
def corr_fixed(g, khi, w=0):
    """exact correlation of w.L ^ g.F_khi(L) over uniform L"""
    c = 1.0
    for (u, a, b), k in zip(groups(g, w), key_nibbles(khi)): c *= C[u][a][b][k] / 16.0
    return c
def stats(g, w=0):
    """active groups, fraction of keys with nonzero correlation, key-averaged weight, best-key weight (of corr^2)"""
    act = 0; frac = 1.0; mean = 1.0; best = 1.0
    for (u, a, b) in groups(g, w):
        row = C[u][a][b]
        if u or a or b: act += 1
        frac *= sum(1 for v in row if v) / 16.0; mean *= sum(v * v for v in row) / (16 * 256.0); best *= max(v * v for v in row) / 256.0
    lg = lambda x: -math.log2(x) if x > 0 else float('inf')
    return act, frac, lg(mean), lg(best)
