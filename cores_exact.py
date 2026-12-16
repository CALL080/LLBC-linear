#!/usr/bin/env python3
"""Exact distribution, over ALL 2^64 round keys, of the correlation of a core (input mask 0, output mask alpha) of the
LLBC round function with rotation amounts (b1, b2), by Theorem 1 of the paper.

The correlation is 2^-64 Tr prod_j P_j Q_j(e_j); each key cell e_j enters one factor only, and each factor takes at most 16 values.
The factors are multiplied one after the other and the distinct partial products are kept with their multiplicities (a product and
its negative are merged). The result is the exact number of keys for every value of |Tr|.

    python3 -I cores_exact.py <b1> <b2> <file with one mask per line (first column, hexadecimal, leftmost digit = cell 0)> [cap]
    python3 -I cores_exact.py <b1> <b2> <mask> [<mask> ...]

Output (tab separated): mask, active S2 cells, active S1 cells, key-averaged weight, fraction of keys with nonzero correlation,
smallest / median / largest weight among those keys, number of distinct weights, largest number of partial products.
Python 3.8+, standard library only.
"""
import math, os, sys

S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
PAR = [bin(x).count('1') & 1 for x in range(16)]
M64 = (1 << 64) - 1
def rotl(x, r): r %= 64; return ((x << r) | (x >> (64 - r))) & M64 if r else x
def cell(x, j): return (x >> (60 - 4 * (j % 16))) & 15
def mixword(ML, MR, b1, b2):
    U0 = rotl(ML ^ MR, b1) ^ ML; U1 = rotl(U0, b2) ^ ML ^ MR; U2 = rotl(U1, b1) ^ U0
    return U2 ^ rotl(U2, b2) ^ U1
def hats(alpha, b1, b2):
    par = lambda x: bin(x).count('1') & 1
    return (sum(par(alpha & mixword(1 << i, 0, b1, b2)) << i for i in range(64)), sum(par(alpha & mixword(0, 1 << i, b1, b2)) << i for i in range(64)))

def exact(alpha, b1, b2, cap=2000000):
    """{|Tr|: number of keys} over the 16^16 round keys, largest number of partial products; (None, n) if more than cap products occur"""
    a_hat, b_hat = hats(alpha, b1, b2); q, d = divmod((b2 - b1) % 64, 4); nh, nl = 1 << d, 1 << (4 - d)
    st = {tuple(int(r == c) for r in range(nh) for c in range(nh)): 1}; top = 1
    for j in range(16):
        bj, aj = cell(b_hat, j), cell(a_hat, j - q)
        P = [[1 - 2 * PAR[bj & S1[h << (4 - d) | l]] for l in range(nl)] for h in range(nh)]
        Ms = {}
        for e in range(16):
            Q = [[1 - 2 * PAR[aj & S2[(l << d | hp) ^ e]] for hp in range(nh)] for l in range(nl)]
            M = tuple(sum(P[r][t] * Q[t][c] for t in range(nl)) for r in range(nh) for c in range(nh)); Ms[M] = Ms.get(M, 0) + 1
        nst = {}
        for T, c in st.items():
            for M, c2 in Ms.items():
                R = tuple(sum(T[nh * r + t] * M[nh * t + cc] for t in range(nh)) for r in range(nh) for cc in range(nh))
                if R < tuple(-x for x in R): R = tuple(-x for x in R)
                nst[R] = nst.get(R, 0) + c * c2
        st = nst; top = max(top, len(st))
        if len(st) > cap: return None, top
    out = {}
    for T, c in st.items():
        tr = abs(sum(T[nh * i + i] for i in range(nh))); out[tr] = out.get(tr, 0) + c
    assert sum(out.values()) == 16 ** 16
    return out, top

def line(alpha, b1, b2, cap):
    a_hat, b_hat = hats(alpha, b1, b2); s2 = sum(cell(a_hat, j) != 0 for j in range(16)); s1 = sum(cell(b_hat, j) != 0 for j in range(16))
    dist, top = exact(alpha, b1, b2, cap)
    if dist is None: return f'{alpha:016x}\t{s2}\t{s1}\tnot computed (more than {cap} partial products)'
    tot = 16 ** 16; nz = {tr: c for tr, c in dist.items() if tr}; cnz = sum(nz.values())
    if not nz: return f'{alpha:016x}\t{s2}\t{s1}\tinf\t0\t-\t-\t-\t0\t{top}'
    wt = lambda tr: -2 * math.log2(tr / 2 ** 64)
    wbar = -math.log2(sum(c * tr * tr for tr, c in nz.items()) / tot / 2 ** 128); acc = 0
    for tr in sorted(nz, reverse=True):
        acc += nz[tr]
        if 2 * acc >= cnz: med = wt(tr); break
    frac = 'all keys' if cnz == tot else f'{cnz / tot:.6f}'
    return f'{alpha:016x}\t{s2}\t{s1}\t{wbar:.4f}\t{frac}\t{wt(max(nz)):.2f}\t{med:.2f}\t{wt(min(nz)):.2f}\t{len(nz)}\t{top}'

if __name__ == '__main__':
    b1, b2 = int(sys.argv[1]), int(sys.argv[2]); rest = sys.argv[3:]; cap = 2000000
    if os.path.isfile(rest[0]):
        masks = [int(l.split()[0], 16) for l in open(rest[0]) if l.strip() and l[0] not in '#g' and 'inf' not in l.split('\t')[3:4]]
        if len(rest) > 1: cap = int(rest[1])
    else: masks = [int(x, 16) for x in rest]
    print(f'# rotations ({b1}, {b2}), d = {(b2 - b1) % 4}; exact over all 2^64 round keys; {len(masks)} masks')
    print('mask\tactive S2 cells\tactive S1 cells\tkey-averaged weight\tkeys with nonzero correlation\tsmallest weight\tmedian weight\tlargest weight\tdistinct weights\tpartial products', flush=True)
    for a in masks: print(line(a, b1, b2, cap), flush=True)
