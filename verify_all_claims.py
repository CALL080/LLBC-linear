#!/usr/bin/env python3
"""Clean-room check of the numbers of the paper
  "Linear Cryptanalysis of the LLBC Block Cipher Family: Exact Fixed-Key Correlations and Weak Keys".

Written from the text of the paper only (Sections II, IV and VII); it shares no code with the programs that
produced the results. Python 3.8+, standard library only, one core, about three minutes.

    python3 -I verify_all_claims.py            all checks
    python3 -I verify_all_claims.py quick      skips the 16-bit and 20-bit exhaustive checks of Theorem 1

Conventions of the paper: words are integers, x <<< r is a left rotation, cell 0 is the most significant
4-bit cell, masks are printed in hexadecimal with the leftmost digit = cell 0.
Not covered here (see README): the SAT results of Table "trails", the enumerations of cores, the counts of weak
keys over all masks, and the measurements (their raw outputs are checked by check_tables.py).
"""
import math, random, sys, time
from functools import reduce

S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
PAR = [bin(x).count('1') & 1 for x in range(16)]
def par(x): return bin(x).count('1') & 1
def rotl(x, r, n=64):
    r %= n
    return ((x << r) | (x >> (n - r))) & ((1 << n) - 1) if r else x
def rotr(x, r, n=64): return rotl(x, n - r % n, n)
def cell(x, j, n=64): return (x >> (n - 4 * (j % (n // 4) + 1))) & 15          # cell 0 = most significant
def cells(x, n=64): return [cell(x, j, n) for j in range(n // 4)]
def sub(S, x, n=64): return reduce(lambda y, c: (y << 4) | S[c], cells(x, n), 0)
def mixword(ML, MR, b1, b2, n=64):                                              # Section II
    U0 = rotl(ML ^ MR, b1, n) ^ ML
    U1 = rotl(U0, b2, n) ^ ML ^ MR
    U2 = rotl(U1, b1, n) ^ U0
    return U2 ^ rotl(U2, b2, n) ^ U1
def F(L, k, b1, b2, n=64):                                                      # F_k(L) = M(S2((L ^ k) <<< b2), S1(L <<< b1))
    return mixword(sub(S2, rotl(L ^ k, b2, n), n), sub(S1, rotl(L, b1, n), n), b1, b2, n)
def AT(g, b1, b2, n=64): return sum(par(g & mixword(1 << i, 0, b1, b2, n)) << i for i in range(n))   # A^T gamma
def BT(g, b1, b2, n=64): return sum(par(g & mixword(0, 1 << i, b1, b2, n)) << i for i in range(n))   # B^T gamma
def mul(X, Y): return [[sum(X[r][t] * Y[t][c] for t in range(len(Y))) for c in range(len(Y[0]))] for r in range(len(X))]
def sgn(bit): return 1 - 2 * bit

# ---------------------------------------------------------------- Theorem 1 (trace formula), exactly as printed
def ring_matrices(w, a_hat, b_hat, k, b1, b2, n=64):
    """the matrices P_j Q_j of Theorem 1 (integer entries), j = 0..n/4-1"""
    m = n // 4; q, d = divmod((b2 - b1) % n, 4)
    om = rotl(w, b1, n); kap = rotl(rotl(k, b1, n), 4 * q + d, n); nh, nl = 1 << d, 1 << (4 - d); out = []
    for j in range(m):
        oj, bj, aj, ej = cell(om, j, n), cell(b_hat, j, n), cell(a_hat, j - q, n), cell(kap, j - q, n)
        P = [[sgn(PAR[oj & (h << (4 - d) | l)] ^ PAR[bj & S1[h << (4 - d) | l]]) for l in range(nl)] for h in range(nh)]
        Q = [[sgn(PAR[aj & S2[(l << d | hp) ^ ej]]) for hp in range(nh)] for l in range(nl)]
        out.append(mul(P, Q))
    return out
def thm1(w, gamma, k, b1, b2, n=64, hats=None):
    """numerator of the correlation of w.L ^ gamma.F_k(L); the correlation is the result / 2^n"""
    a_hat, b_hat = hats or (AT(gamma, b1, b2, n), BT(gamma, b1, b2, n))
    T = reduce(mul, ring_matrices(w, a_hat, b_hat, k, b1, b2, n))
    return sum(T[i][i] for i in range(len(T)))
SUBTAB = {}
def brute_sum(w, gamma, k, b1, b2, n):
    if n not in SUBTAB:
        SUBTAB[n] = ([sub(S1, x, n) for x in range(1 << n)], [sub(S2, x, n) for x in range(1 << n)])
    t1, t2 = SUBTAB[n]; mask = (1 << n) - 1; s = 0
    r1, r2 = b1 % n, b2 % n
    for L in range(1 << n):
        x1 = ((L << r1) | (L >> (n - r1))) & mask if r1 else L
        t = L ^ k; x2 = ((t << r2) | (t >> (n - r2))) & mask if r2 else t
        y = mixword(t2[x2], t1[x1], b1, b2, n)
        s += 1 - 2 * (bin((w & L) ^ (gamma & y)).count('1') & 1)
    return s

# ---------------------------------------------------------------- bookkeeping
RES = []
def check(where, text, ok, value=''):
    RES.append(ok); print(f"[{'PASS' if ok else 'FAIL'}] {where}: {text}" + (f'   [{value}]' if value != '' else ''), flush=True)
def near(x, printed, tol=None):
    """x agrees with a number printed in the paper (default tolerance: half a unit of its last decimal)"""
    if tol is None:
        s = repr(printed); tol = 0.5 * 10 ** -(len(s.split('.')[1]) if '.' in s else 0)
    return abs(x - printed) <= tol + 1e-9
def hx(x): return f'{x:016x}'
QUICK = len(sys.argv) > 1 and sys.argv[1] == 'quick'
t00 = time.time(); rng = random.Random(20261215)

# ================================================================ Section II / IV-C: S-boxes, the relation between S1 and S2
check('Table S-boxes', 'S1 and S2 are permutations', sorted(S1) == list(range(16)) and sorted(S2) == list(range(16)))
dist = {}; const = {}
for a in range(1, 16):
    for b in range(1, 16):
        for e in range(16):
            c = sum(sgn(PAR[a & S2[x ^ e]] ^ PAR[b & S1[x]]) for x in range(16))
            dist[abs(c)] = dist.get(abs(c), 0) + 1
            if abs(c) == 16: const.setdefault((a, b), []).append(e)
check('Sec. IV-C', '|16c| = 0, 4, 8, 12, 16 for 1754, 1264, 552, 16, 14 of the 3600 triples',
      dist == {0: 1754, 4: 1264, 8: 552, 12: 16, 16: 14}, dict(sorted(dist.items())))
TAB = {(1, 8): [0, 1, 6, 7], (2, 2): [1], (3, 0xA): [1], (3, 0xD): [0xC], (0xC, 5): [7], (0xD, 0xA): [0xA], (0xD, 0xD): [7], (0xF, 0xF): [3, 5, 9, 0xF]}
check('Table "fourteen triples"', 'the constant triples (a, b, e) are exactly those of the table', const == TAB)

# ================================================================ Section II: MixWord is linear; q and d
ok = True
for (b1, b2) in ((3, 19), (5, 19)):
    for _ in range(200):
        x, y, x2, y2 = (rng.getrandbits(64) for _ in range(4))
        ok &= mixword(x ^ x2, y ^ y2, b1, b2) == mixword(x, y, b1, b2) ^ mixword(x2, y2, b1, b2)
check('Sec. IV-A', 'MixWord is linear for (3, 19) and (5, 19)', ok)
check('Sec. IV-B', '(3, 19): q = 4, d = 0;  (5, 19): q = 3, d = 2', divmod(16, 4) == (4, 0) and divmod(14, 4) == (3, 2))

# ================================================================ Theorem 1 against exhaustive computation on scaled-down versions
def sparse(n): return sum(rng.choice((0, rng.randrange(1, 16))) << (4 * i) for i in range(n // 4))
def run_small(n, pairs, reps):
    bad = tot = nz = 0
    for (b1, b2) in pairs:
        for r in range(reps):
            w = 0 if r == 0 else sparse(n); g = sparse(n) or 1; k = rng.getrandbits(n)
            t = thm1(w, g, k, b1, b2, n); s = brute_sum(w, g, k, b1, b2, n)
            tot += 1; nz += s != 0; bad += t != s
    return bad, tot, nz
bad, tot, nz = run_small(12, [(b1, b2) for b1 in range(12) for b2 in range(12)], 3)
check('Theorem 1', f'12-bit words, all 144 pairs (b1, b2), {tot} cases: formula = exhaustive sum', bad == 0, f'{nz} nonzero values')
if not QUICK:
    bad, tot, nz = run_small(16, [(b1, b2) for b1 in range(16) for b2 in range(16)], 1)
    check('Theorem 1', f'16-bit words, all 256 pairs (b1, b2), {tot} cases: formula = exhaustive sum', bad == 0, f'{nz} nonzero values')
    bad, tot, nz = run_small(20, [(3, 19), (5, 19)], 8)
    check('Theorem 1', f'20-bit words, (3, 19) and (5, 19), {tot} cases: formula = exhaustive sum', bad == 0, f'{nz} nonzero values')

# ================================================================ cores of LLBC-128-128 (Corollary 1, d = 0)
B128 = (3, 19)
SWAP = False                                              # True: the other order of the MixWord inputs (Appendix A), S1 output = M_L
def hats(alpha, bb): return (BT(alpha, *bb), AT(alpha, *bb)) if SWAP else (AT(alpha, *bb), BT(alpha, *bb))
def cell_values(alpha):
    """for each cell j: None (inactive), [] (always zero) or the 16 integers 16 c_j(e), e = 0..15, for input mask 0"""
    a_hat, b_hat = hats(alpha, B128); out = []
    for j in range(16):
        a, b = cell(a_hat, j - 4), cell(b_hat, j)
        if a == 0 and b == 0: out.append(None)
        elif a == 0 or b == 0: out.append([])
        else: out.append([sum(sgn(PAR[a & S2[u ^ e]] ^ PAR[b & S1[u]]) for u in range(16)) for e in range(16)])
    return out
def core_dist(alpha):
    """distribution of the core weight over a uniform key: {weight: probability} (zero correlation left out)"""
    d = {0.0: 1.0}
    for v in cell_values(alpha):
        if v is None: continue
        nd = {}
        for w0, p0 in d.items():
            for c in v:
                if c: nd[round(w0 - 2 * math.log2(abs(c) / 16), 9)] = nd.get(round(w0 - 2 * math.log2(abs(c) / 16), 9), 0.0) + p0 / 16
        d = nd
    return d
def conv(d1, d2):
    out = {}
    for w1, p1 in d1.items():
        for w2, p2 in d2.items(): out[round(w1 + w2, 9)] = out.get(round(w1 + w2, 9), 0.0) + p1 * p2
    return out
def wbar(d): return -math.log2(sum(p * 2 ** -w for w, p in d.items()))
def lg(x): return math.log2(x)
def nact(alpha): return sum(v is not None for v in cell_values(alpha))
def best_key(alpha):
    """a round key k for which every active cell has its largest |c_j|"""
    v = cell_values(alpha); kap = 0
    for j in range(16):
        e = 0 if v[j] is None else max(range(16), key=lambda t: abs(v[j][t]))
        kap |= e << (60 - 4 * ((j - 4) % 16))            # e_j is cell j - q of (k <<< b1) <<< (4q + d) = k <<< b2
    return rotr(kap, 19)

A = 0x58c613de50531bb8                                    # ---------------- Section III, the optimal seven-round trail
a_hat, b_hat = hats(A, B128)
check('Table "trail7"', 'A^T alpha = fb40f09004a00040 and B^T alpha = 00c02ba0909001b0', (a_hat, b_hat) == (0xfb40f09004a00040, 0x00c02ba0909001b0), f'{hx(a_hat)} {hx(b_hat)}')
v1, v2 = 0x00508b50603001b0, 0x8b50603001b00050
check('Sec. III', 'v1 >>> 3 = v2 >>> 19 (the input masks cancel on L_i)', rotr(v1, 3) == rotr(v2, 19))
LAT = lambda S, v, b: sum(sgn(PAR[v & x] ^ PAR[b & S[x]]) for x in range(16))
wt = lambda c: -2 * math.log2(abs(c) / 16)
l1 = [LAT(S1, cell(v1, j), cell(b_hat, j)) for j in range(16)]; l2 = [LAT(S2, cell(v2, j), cell(a_hat, j)) for j in range(16)]
act1 = [j for j in range(16) if cell(b_hat, j)]; act2 = [j for j in range(16) if cell(a_hat, j)]
check('Table "trail7"', 'the trail is valid: every S-box transition has a nonzero correlation, inactive cells have masks 0',
      all(l1[j] for j in act1) and all(l2[j] for j in act2) and all(cell(v1, j) == 0 for j in range(16) if j not in act1) and all(cell(v2, j) == 0 for j in range(16) if j not in act2))
w1s, w2s = sum(wt(l1[j]) for j in act1), sum(wt(l2[j]) for j in act2)
check('Table "trail7"', '16 active S-boxes per active round, weight 20 (S1 side) + 16 (S2 side) = 36; 7 rounds: 48 S-boxes, weight 108',
      len(act1) + len(act2) == 16 and (w1s, w2s) == (20.0, 16.0), f'{len(act1)} + {len(act2)} S-boxes, weights {w1s:g} + {w2s:g}')
check('Table "trail7"', 'all correlations are 1/2 in absolute value except cells 6 and 8 of the S1 layer (1/4)',
      [j for j in act1 if abs(l1[j]) != 8] == [6, 8] and all(abs(l1[j]) == 4 for j in (6, 8)) and all(abs(l2[j]) == 8 for j in act2))
best = []; ties = {}
for j in range(16):                                       # v2 = v1 <<< 16, so cell j - 4 of v2 equals cell j of v1
    a, b = cell(a_hat, j - 4), cell(b_hat, j)
    ws = [(wt(LAT(S1, t, b)) if b else 0.0) + (wt(LAT(S2, t, a)) if a else 0.0) if (LAT(S1, t, b) if b else t == 0) and (LAT(S2, t, a) if a else t == 0) else None for t in range(16)]
    ok_ws = [x for x in ws if x is not None]; best.append(min(ok_ws)); ties[j] = sum(x == min(ok_ws) for x in ok_ws)
check('Table "trail7"', 'no other choice of the input masks of this core has a smaller weight than 36; cells 4 and 8 have 2 and 4 equal choices',
      sum(best) == 36.0 and ties[4] == 2 and ties[8] == 4 and all(ties[j] == 1 for j in range(16) if j not in (4, 8)), f'minimum {sum(best):g}')
free = sum(min(wt(LAT(S1, t, cell(b_hat, j))) for t in range(16) if LAT(S1, t, cell(b_hat, j))) for j in act1) + sum(min(wt(LAT(S2, t, cell(a_hat, j))) for t in range(16) if LAT(S2, t, cell(a_hat, j))) for j in act2)
check('Table "trails"', 'upper bounds 104 (six rounds) and 140 (eight rounds): two or three cores followed by one active round whose input masks are free (weight 32)',
      free == 32.0 and 72 + free == 104 and 108 + free == 140, f'last round {free:g}')
d58 = core_dist(A); p58 = sum(d58.values())
check('Sec. III', 'key-averaged weight of this core 28.85; nonzero for 1.36% of the round keys', near(wbar(d58), 28.85) and near(100 * p58, 1.36), f'{wbar(d58):.3f}, {100 * p58:.3f}%')
check('Sec. III', 'for those keys |correlation| between 2^-8.4 and 2^-14', near(min(d58) / 2, 8.4) and near(max(d58) / 2, 14, 0.5), f'2^-{min(d58) / 2:.2f} .. 2^-{max(d58) / 2:.2f}')
check('Sec. III', '7 rounds: fraction 2^-18.6 of the keys, squared correlation between 2^-50.5 and 2^-84', near(-3 * lg(p58), 18.6) and near(3 * min(d58), 50.5) and near(3 * max(d58), 84, 0.5),
      f'2^{3 * lg(p58):.2f}, 2^-{3 * min(d58):.2f} .. 2^-{3 * max(d58):.2f}')

M1, M2, M3, M4, M5 = 0x04186493e8109752, 0x034fe3441f8c91af, 0x0004580481001934, 0x040cce74f7be69d7, 0x18c67bdec3d31bb9   # ---- Section V
d1, d2, d3, d4, d5 = (core_dist(x) for x in (M1, M2, M3, M4, M5))
check('Table "cores128"', '04186493e8109752: key-averaged weight 27.53, nonzero for 2^-8.8 of the keys, 9 active cells', near(wbar(d1), 27.53) and near(-lg(sum(d1.values())), 8.8) and nact(M1) == 9,
      f'{wbar(d1):.3f}, 2^{lg(sum(d1.values())):.2f}, {nact(M1)} cells')
check('Table "cores128"', '034fe3441f8c91af: nonzero for 2^-4.00 of the keys', near(-lg(sum(d2.values())), 4.00) and nact(M2) <= 9, f'2^{lg(sum(d2.values())):.3f}, {nact(M2)} cells')
check('Table "cores128"', '0004580481001934: best keys weight 8.49 (correlation 2^-4.25); nonzero for 2^-7.12 of the keys; weights 8.49 to 30',
      near(min(d3), 8.49) and near(min(d3) / 2, 4.25) and near(-lg(sum(d3.values())), 7.12) and near(max(d3), 30, 0.5) and nact(M3) <= 9, f'{min(d3):.3f} .. {max(d3):.2f}, 2^{lg(sum(d3.values())):.3f}')
check('Sec. V-A', '040cce74f7be69d7: ten active cells, weight 6.15 for the best keys', nact(M4) == 10 and near(min(d4), 6.15), f'{nact(M4)} cells, {min(d4):.3f}')
check('Sec. VII-F', '18c67bdec3d31bb9: key-averaged weight 28.05', near(wbar(d5), 28.05), f'{wbar(d5):.3f}')
kb = best_key(M3); num = thm1(0, M3, kb, *B128); c_best = num / 2 ** 64
check('Table "corr"', 'predicted correlations for 3, 5, 7, 9 rounds: 5.2734e-2, 2.7809e-3, 1.4665e-4, 7.733e-6 in absolute value',
      all(abs(abs(c_best) ** n - v) < 1e-4 * v for n, v in ((1, 5.2734e-2), (2, 2.7809e-3), (3, 1.4665e-4), (4, 7.733e-6))), f'|c| = {abs(c_best):.6e} = 2^{lg(abs(c_best)):.3f}')
check('Sec. V-C', 'nine rounds: the measured correlation 8.209e-6 is 2^-16.9 (squared 2^-33.8) and 8.6 times the noise 2^-20; predicted 2^-16.98', near(-lg(8.209e-6), 16.9) and near(-2 * lg(8.209e-6), 33.8) and near(8.209e-6 * 2 ** 20, 8.6) and near(-4 * lg(abs(c_best)), 16.98), f'2^{lg(8.209e-6):.3f}, {8.209e-6 * 2 ** 20:.2f}, predicted 2^{4 * lg(abs(c_best)):.3f}')
# fixed-key statements of Section VII-F
d1n = {w: p / sum(d1.values()) for w, p in d1.items()}; d1_4 = reduce(conv, [d1n] * 4); acc = 0.0
for w in sorted(d1_4):
    acc += d1_4[w]
    if acc >= 0.5: med = w; break
check('Sec. VII-F', '04186493e8109752, four cores: all nonzero for 2^-35.2 of the keys; median weight 82.8 for these keys', near(-4 * lg(sum(d1.values())), 35.2) and near(med, 82.8), f'2^{4 * lg(sum(d1.values())):.2f}, median {med:.2f}')
d5_4 = reduce(conv, [d5] * 4); d5_3 = reduce(conv, [d5] * 3)
p100 = sum(p for w, p in d5_4.items() if w <= 100 + 1e-9); p80 = sum(p for w, p in d5_3.items() if w <= 80 + 1e-9)
check('Sec. VII-F', '18c67bdec3d31bb9, four cores: nonzero for 2^-16.4 of the keys, weight <= 100 for 2^-19.7', near(-lg(sum(d5_4.values())), 16.4) and near(-lg(p100), 19.7), f'2^{lg(sum(d5_4.values())):.2f}, 2^{lg(p100):.2f}')
check('Sec. VII-F', '18c67bdec3d31bb9, three cores: nonzero for 2^-12.3 of the keys, weight <= 80 for 2^-13.3 (2^114.7 keys)', near(-lg(sum(d5_3.values())), 12.3) and near(-lg(p80), 13.3), f'2^{lg(sum(d5_3.values())):.2f}, 2^{lg(p80):.2f}')

SWAP = True                                               # ---------------- Appendix A
dA, dB = core_dist(0x0416e4805ff120cf), core_dist(0x16b45462c8533432); cB = 2 ** (-min(dB) / 2)
check('Appendix A', 'other order of the MixWord inputs: 0416e4805ff120cf has key-averaged weight 27.12; 16b45462c8533432 has weight 7.66 for its best keys',
      near(wbar(dA), 27.12) and near(min(dB), 7.66), f'{wbar(dA):.3f}, {min(dB):.3f}')
check('Appendix A', 'predicted correlations 7.0313e-2, 4.9438e-3, 3.476e-4, 2.444e-5 for 3, 5, 7, 9 rounds (absolute values)',
      all(abs(cB ** n - v) < 1e-4 * v for n, v in ((1, 7.0313e-2), (2, 4.9438e-3), (3, 3.476e-4), (4, 2.444e-5))), f'|c| = {cB:.6e}')
SWAP = False
# ================================================================ the real 64-bit round function: Monte Carlo, Lemma 1
N = 1 << 15; s1 = s3 = 0
keys = [(rng.getrandbits(64), rng.getrandbits(64)) for _ in range(3)]        # (K_i, k_i) for three rounds; round 1 holds the core
keys[1] = (keys[1][0], kb)
def rnd(L, R, K, k, bb): return F(L, k, *bb) ^ R ^ K, L ^ k
for _ in range(N):
    L = rng.getrandbits(64); s1 += sgn(par(M3 & F(L, kb, *B128)))
    L0, R0 = rng.getrandbits(64), rng.getrandbits(64); L, R = L0, R0
    for (K, k) in keys: L, R = rnd(L, R, K, k, B128)
    s3 += sgn(par(M3 & (L0 ^ R)))
check('Corollary 1', f'64-bit round function, 2^15 random inputs: measured correlation {s1 / N:+.4f} = formula {c_best:+.4f} within 4 N^-1/2', abs(s1 / N - c_best) < 4 / math.sqrt(N))
check('Sec. IV-D', f'three rounds, alpha.L_0 ^ alpha.R_3: |measured| {abs(s3 / N):.4f} = |core correlation| {abs(c_best):.4f} within 4 N^-1/2', abs(abs(s3 / N) - abs(c_best)) < 4 / math.sqrt(N))
ok = True
for bb in (B128, (5, 19)):
    for n in (1, 2, 4):
        ks = [(rng.getrandbits(64), rng.getrandbits(64)) for _ in range(2 * n + 1)]; cs = set()
        for _ in range(20):
            L, R = rng.getrandbits(64), rng.getrandbits(64); acc = L
            for i, (K, k) in enumerate(ks):
                if i % 2 == 1: acc ^= F(L, k, *bb)
                L, R = rnd(L, R, K, k, bb)
            cs.add(acc ^ R)
        ok &= len(cs) == 1
check('Lemma 1', 'L_i0 ^ R_(i0+2n+1) ^ (sum of the n round functions) does not depend on the plaintext (n = 1, 2, 4; both ciphers)', ok)

# ================================================================ LLBC-128-256 (d = 2)
B256 = (5, 19); AL1, AL2 = 0x012cc5808eb23da6, 0x0adbcadd0c2e813f; EXACT = {}
def kron(X, Y): return [[X[i][j] * Y[k][l] for j in range(len(X[0])) for l in range(len(Y[0]))] for i in range(len(X)) for k in range(len(Y))]
def wbar256(alpha):
    """exact key-averaged weight: E_k[Tr(prod M_j)^2] = Tr prod E_e[M_j(e) (x) M_j(e)], the key cells e_j being independent and uniform"""
    a_hat, b_hat = hats(alpha, B256); T = None
    for j in range(16):
        acc = [[0] * 16 for _ in range(16)]
        for e in range(16):
            k = rotr(e << (60 - 4 * ((j - 3) % 16)), 19)                       # the key with e_j = e and all other key cells 0
            Mj = ring_matrices(0, a_hat, b_hat, k, *B256)[j]; KK = kron(Mj, Mj)
            acc = [[acc[r][c] + KK[r][c] for c in range(16)] for r in range(16)]
        T = acc if T is None else mul(T, acc)
    return -math.log2(sum(T[i][i] for i in range(16)) / 16 ** 16 / 2 ** 128)
def exact_dist256(alpha, cap=400000):
    """exact distribution of the trace over the 16^16 keys, by counting the distinct partial products; None if more than cap products occur"""
    a_hat, b_hat = hats(alpha, B256); st = {(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1): 1}
    for j in range(16):
        Ms = {}
        for e in range(16):
            Mj = ring_matrices(0, a_hat, b_hat, rotr(e << (60 - 4 * ((j - 3) % 16)), 19), *B256)[j]; key = tuple(x for row in Mj for x in row); Ms[key] = Ms.get(key, 0) + 1
        nst = {}
        for T, c in st.items():
            for Mj, c2 in Ms.items():
                P = tuple(sum(T[4 * r + t] * Mj[4 * t + cc] for t in range(4)) for r in range(4) for cc in range(4)); nst[P] = nst.get(P, 0) + c * c2
        st = nst
        if len(st) > cap: return None
    out = {}
    for T, c in st.items():
        tr = abs(T[0] + T[5] + T[10] + T[15]); out[tr] = out.get(tr, 0) + c
    return out
wb1, wb2 = wbar256(AL1), wbar256(AL2)
check('Table "cmp"', 'alpha_1 = 012cc5808eb23da6: key-averaged weight 29.06 (exact, by averaging the trace formula)', near(wb1, 29.06), f'{wb1:.4f}')
check('Sec. VI', 'alpha_2 = 0adbcadd0c2e813f: key-averaged weight 33.00', near(wb2, 33.00), f'{wb2:.4f}')
for name, al in (('alpha_1', AL1), ('alpha_2', AL2)):
    ed = exact_dist256(al)
    if ed is None: print(f'       ({name}: exact distribution over all keys not computed, too many partial products; sampled below)')
    else:
        tot = sum(ed.values()); assert tot == 16 ** 16
        EXACT[al] = {(-2 * math.log2(tr / 2 ** 64) if tr else None): c / tot for tr, c in ed.items()}
def sample(alpha, cnt):
    h = hats(alpha, B256); ws = []
    for _ in range(cnt):
        t = thm1(0, alpha, rng.getrandbits(64), *B256, hats=h)
        ws.append(None if t == 0 else -2 * math.log2(abs(t) / 2 ** 64))
    return ws
def summary(al):
    """(fraction of keys with nonzero correlation, smallest, median, largest weight among them, {weight: fraction})"""
    dd = {w: p for w, p in EXACT[al].items() if w is not None}; pz = sum(dd.values()); acc = 0.0
    for w in sorted(dd):
        acc += dd[w]
        if acc >= pz / 2: return pz, min(dd), w, max(dd), dd
e1 = summary(AL1); e2 = summary(AL2)
check('Sec. VI', 'the exact distributions reproduce the key-averaged weights 29.06 and 33.00 (two independent computations)',
      all(abs(-math.log2(sum(p * 2 ** -w for w, p in e[4].items())) - wb) < 1e-9 for e, wb in ((e1, wb1), (e2, wb2))))
check('Sec. VI', 'alpha_1, all 2^64 round keys: nonzero for 48.7%, weights between 21.6 and 36.0, median 30.0', near(100 * e1[0], 48.7) and near(e1[1], 21.6) and near(e1[3], 36.0) and near(e1[2], 30.0),
      f'{100 * e1[0]:.3f}%, {e1[1]:.2f} .. {e1[3]:.2f}, median {e1[2]:.2f}, {len(e1[4])} distinct weights')
check('Sec. VI', 'alpha_1: the smallest weight is attained by a fraction 2^-16 of the round keys; two such cores give the correlation 3.187e-7, which is 2.67 N^-1/2 for N = 2^46',
      e1[4][e1[1]] == 2 ** -16 and abs(2 ** -e1[1] * 1e7 - 3.187) < 0.0005 and abs(2 ** -e1[1] * 2 ** 23 - 2.67) < 0.005, f'fraction 2^{math.log2(e1[4][e1[1]]):.2f}, weight {e1[1]:.4f}, product {2 ** -e1[1]:.4e}')
check('Sec. VI', 'alpha_2, all 2^64 round keys: never zero; weight 29.66, 32.83, 36.00 for 1/16, 1/4, 11/16 of the keys',
      None not in EXACT[AL2] and sorted((round(w, 2), p) for w, p in e2[4].items()) == [(29.66, 1 / 16), (32.83, 1 / 4), (36.0, 11 / 16)], sorted((round(w, 2), p) for w, p in e2[4].items()))
check('Table "kr"', 'alpha_1: four cores are all nonzero for 5.6% of the key tuples; alpha_2: three cores have total weight at most 108 for every key', near(100 * e1[0] ** 4, 5.6) and e2[3] * 3 <= 108 + 1e-9,
      f'{100 * e1[0] ** 4:.2f}%, largest total weight {3 * e2[3]:.2f}')
ws1 = sample(AL1, 2000); nz1 = [w for w in ws1 if w is not None]
check('Sec. VI', 'cross-check by sampling 2000 keys, alpha_1: nonzero for about 47%, weights between 21.6 and 36.0',
      0.43 <= len(nz1) / 2000 <= 0.51 and min(nz1) >= 21.55 and max(nz1) <= 36.05, f'{100 * len(nz1) / 2000:.1f}%, {min(nz1):.2f} .. {max(nz1):.2f}, median {sorted(nz1)[len(nz1) // 2]:.2f}')
ws2 = sample(AL2, 2000); vals = sorted(set(round(w, 2) for w in ws2 if w is not None))
check('Sec. VI', 'cross-check by sampling 2000 keys, alpha_2: never zero, weights only 29.66, 32.83, 36.00; about 69% have 36.00',
      None not in ws2 and vals == [29.66, 32.83, 36.0] and 0.65 <= sum(round(w, 2) == 36.0 for w in ws2) / 2000 <= 0.73, f'{vals}, {100 * sum(round(w, 2) == 36.0 for w in ws2) / 2000:.1f}% at 36.00')

# ================================================================ Section VII: masks, linear structures, key bits
def ls_dim(S, a): return int(math.log2(1 + sum(len(set(PAR[a & S[x ^ dl]] ^ PAR[a & S[x]] for x in range(16))) == 1 for dl in range(1, 16))))
check('Sec. VII-A', 'components with linear structures: a.S2 for a in {1, E, F}, b.S1 for b in {7, 8, F}, each with a 2-dimensional space; no others',
      [a for a in range(1, 16) if ls_dim(S2, a)] == [1, 0xE, 0xF] and [b for b in range(1, 16) if ls_dim(S1, b)] == [7, 8, 0xF] and all(ls_dim(S2, a) == 2 for a in (1, 0xE, 0xF)) and all(ls_dim(S1, b) == 2 for b in (7, 8, 0xF)))
def side(S, hat): return [j for j in range(16) if cell(hat, j) and ls_dim(S, cell(hat, j))], sum(4 - ls_dim(S, cell(hat, j)) for j in range(16) if cell(hat, j))
KRM = [(M1, B128, 0x08812040d0100440, [3, 10], 32, 0x07300488f090d080, [1, 6, 7, 8, 14], 26), (M5, B128, 0xbb0008300420003b, [], 32, 0x00c97e00029003b0, [4], 30),
       (AL1, B256, 0x0000b5c5800008b0, [], 28, 0x0300000396b79000, [11], 26), (AL2, B256, 0xf0088006f000074a, [0, 8], 28, 0x8ff3f00100050000, [0, 1, 2, 4], 20)]
KB = {}
for (al, bb, ea, la, ba, eb, lb, bbits) in KRM:
    a_hat, b_hat = hats(al, bb); sa, sb = side(S2, a_hat), side(S1, b_hat); KB[al] = (sa[1], sb[1])
    check('Table "krmasks"', f'{hx(al)}: a^ = {hx(ea)} (cells with linear structures {la}, {ba} key bits), b^ = {hx(eb)} ({lb}, {bbits})',
          (a_hat, b_hat) == (ea, eb) and sa == (la, ba) and sb == (lb, bbits), f'{hx(a_hat)} {sa}, {hx(b_hat)} {sb}')

# key schedule of LLBC-128-128: K_(j+2) = G^2(K_(j+1)) ^ K_j ^ RC_j; with K = w0 || w1 || w2 || w3 (16-bit words, w0 most significant),
# G(K) = (w0 <<< 3 ^ w2) || (w1 <<< 1 ^ w3) || (w0 <<< 3) || (w1 <<< 1)      (Eq. (3) of the design paper)
def G(K):
    w0, w1, w2, w3 = (K >> 48) & 0xFFFF, (K >> 32) & 0xFFFF, (K >> 16) & 0xFFFF, K & 0xFFFF
    return ((rotl(w0, 3, 16) ^ w2) << 48) | ((rotl(w1, 1, 16) ^ w3) << 32) | (rotl(w0, 3, 16) << 16) | rotl(w1, 1, 16)
GC = [G(G(1 << i)) for i in range(64)]                                         # columns of G^2
def G2forms(fs): return [reduce(lambda p, q: p ^ q, [fs[i] for i in range(64) if GC[i] >> o & 1], 0) for o in range(64)]
def rank(forms):
    piv = {}
    for f in forms:
        while f:
            p = f.bit_length() - 1
            if p not in piv: piv[p] = f; break
            f ^= piv[p]
    return len(piv)
def kr_rank(alpha, n):
    """rank over the master key of the key bits determined by the attack on 2n+3 rounds (plaintext side: K_1, ciphertext side: K_(2n+3))"""
    KS = [[1 << b for b in range(64)], [1 << (64 + b) for b in range(64)]]
    while len(KS) < 2 * n + 4: KS.append([p ^ q for p, q in zip(G2forms(KS[-1]), KS[-2])])
    a_hat, b_hat = hats(alpha, B128); forms = []
    for (S, hat, word, rot) in ((S2, a_hat, KS[1], 19), (S1, b_hat, KS[2 * n + 3], 3)):
        for j in range(16):
            c = cell(hat, j)
            if not c: continue
            lsp = [dl for dl in range(1, 16) if len(set(PAR[c & S[x ^ dl]] ^ PAR[c & S[x]] for x in range(16))) == 1]
            for lam in range(1, 16):                                           # functionals of the cell that vanish on the linear structures
                if all(PAR[lam & dl] == 0 for dl in lsp):
                    forms.append(reduce(lambda p, q: p ^ q, [word[(60 - 4 * j + t - rot) % 64] for t in range(4) if lam >> t & 1], 0))
    return rank(forms)
check('Sec. VII-F', '04186493e8109752, 11 rounds: the 58 determined key bits have rank 58 over the master key', sum(KB[M1]) == 58 and kr_rank(M1, 4) == 58, kr_rank(M1, 4))
check('Sec. VII-F', '18c67bdec3d31bb9, 11 and 9 rounds: 62 determined key bits, rank 62', sum(KB[M5]) == 62 and kr_rank(M5, 4) == 62 and kr_rank(M5, 3) == 62, f'{kr_rank(M5, 4)}, {kr_rank(M5, 3)}')
RC0 = 0x243F6A88
def round_keys(K0, K1, rounds, pos):
    rc = lambda t: rotl(RC0, t, 32) << (32 if pos == 'hi' else 0)
    K = [K0, K1]
    while len(K) < rounds + 2: K.append(G(G(K[-1])) ^ K[-2] ^ rc(len(K) - 2))
    return [(K[i], K[i + 1] ^ rc(i)) for i in range(rounds)]                    # (K_i, k_i)
for pos, K0, K1, wtot, cpred in (('hi', 0x143d3239b98510be, 0xba13aed7bca120f0, 27.81, 6.52e-5), ('lo', 0x614ddaf9b98510fe, 0x3398a9030798de7e, 32.98, None)):
    rk = round_keys(K0, K1, 8, pos); c = 1.0
    for i in (2, 4, 6): c *= thm1(0, M3, rk[i][1], *B128) / 2 ** 64
    check('Sec. V-D', f'master key {hx(K0)} {hx(K1)}, constants in the {"upper" if pos == "hi" else "lower"} half: total weight {wtot} over the cores of rounds 2, 4, 6',
          c != 0 and near(-2 * lg(abs(c)), wtot) and (cpred is None or abs(abs(c) - cpred) < 0.005e-5), f'|c| = {abs(c):.4e}, weight {-2 * lg(abs(c)):.3f}')

# ================================================================ Section VII: complexities
def phi_inv_tail(l2p):
    """x with P(N(0,1) > x) = 2^l2p"""
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if math.log2(0.5 * math.erfc(mid / math.sqrt(2))) > l2p: lo = mid
        else: hi = mid
    return lo
def attack(w, a, kg, R, keybits, f=0, m=1):
    """log2 of N, T2, T3, T4, T (Sections VII-C, VII-D, VII-G)"""
    N = w + 2 * math.log2(phi_inv_tail(math.log2(0.1)) + phi_inv_tail(-a - 1))
    T2 = 64 * f + N + math.log2((f + m) / R); T3 = 64 * f + math.log2(m * 15 * (kg / 4) / R) + kg; T4 = keybits - a + math.log2(m)
    return N, T2, T3, T4, math.log2(2 ** (T2 - T2) + 2 ** (T3 - T2) + 2 ** (T4 - T2)) + T2
check('Sec. VII-F', 'Phi^-1(0.9) = 1.28 and Phi^-1(1 - 2^-59) = 8.70', near(phi_inv_tail(math.log2(0.1)), 1.28) and near(phi_inv_tail(-59), 8.70), f'{phi_inv_tail(math.log2(0.1)):.3f}, {phi_inv_tail(-59):.3f}')
def kg256(al, f): kP, kC = KB[al]; return (kP + kC) + (0, min(kP, kC), kP + kC)[f]
ROWS = [('128, 11 rounds, 04186493e8109752, w = 4 x 27.53', 4 * wbar(d1), 58, sum(KB[M1]), 11, 128, 0, 1, (110.1, 116.8, 113.3, 62.3, 70.0, 113.3)),
        ('128, 11 rounds, 18c67bdec3d31bb9, w = 4 x 28.05', 4 * wbar(d5), 62, sum(KB[M5]), 11, 128, 0, 1, (112.2, 118.9, 115.4, 66.4, 66.0, 115.4)),
        ('128, 9 rounds, 18c67bdec3d31bb9, w <= 80', 80.0, 62, sum(KB[M5]), 9, 128, 0, 1, (80.0, 86.7, None, None, None, 83.6)),
        ('256, 13 rounds, alpha_1, w = 4 x key-averaged weight, f = 2, a = 64', 4 * wb1, 64, kg256(AL1, 2), 13, 256, 2, 1, (116.2, 123.0, 248.9, 241.0, 192.0, 248.9)),
        ('256, 12 rounds, alpha_1, f = 1, a = 144', 4 * wb1, 144, kg256(AL1, 1), 12, 256, 1, 1, (116.2, 124.1, 185.5, 148.6, 112.0, 185.5)),
        ('256, 10 rounds, 64 masks, w <= 100, f = 1, a = 144', 100.0, 144, kg256(AL1, 1), 10, 256, 1, 64, (100.0, 107.9, None, None, None, 174.6)),
        ('256, 10 rounds, alpha_2, w <= 108, f = 1, a = 132', 108.0, 64 + kg256(AL2, 1), kg256(AL2, 1), 10, 256, 1, 1, (108.0, 115.7, None, None, None, 177.4)),
        ('256, 11 rounds, alpha_2, w <= 108, f = 2, a = 64', 108.0, 64, kg256(AL2, 2), 11, 256, 2, 1, (108.0, 114.8, 240.9, 229.0, 192.0, 240.9)),
        ('256, 11 rounds, alpha_2, w <= 108, f = 2, a = 224 (full advantage)', 108.0, 128 + kg256(AL2, 2), kg256(AL2, 2), 11, 256, 2, 1, (108.0, 116.5, 242.6, 229.0, 32.0, 242.6))]
for (name, w, a, kg, R, kbits, f, m, exp) in ROWS:
    got = (w,) + attack(w, a, kg, R, kbits, f, m)
    check('Table "kr"', f'{name}: w, log2 of N, T2, T3, T4, T = {exp}', all(e is None or near(g, e) for g, e in zip(got, exp)), 'kappa_g = %d: ' % kg + ', '.join(f'{g:.3f}' for g in got))
check('Sec. VII-G', 'kappa_g = 80 (f = 1) and 108 (f = 2) for alpha_1; 68 (f = 1) for alpha_2', (kg256(AL1, 1), kg256(AL1, 2), kg256(AL2, 1)) == (80, 108, 68))
for b in (0x0a84ab42312882a4, 0x007083ec1fcdf304, 0x02d6eb08527a5226):
    a_hat, b_hat = hats(b, B256); KB[b] = (side(S2, a_hat)[1], side(S1, b_hat)[1]); got = attack(100.0, 64 + kg256(b, 1), kg256(b, 1), 10, 256, 1, 64)
    check('Table "kr"', f'64 masks, base mask {hx(b)}: D = 2^107.8..107.9 and T = 2^174.5..174.6 as for alpha_1', 107.75 <= got[0] <= 107.95 and 174.45 <= got[4] <= 174.65, f'kappa_g = {kg256(b, 1)}, N 2^{got[0]:.2f}, T 2^{got[4]:.2f}')

print(f'\n{len(RES)} checks, {RES.count(False)} failed, {time.time() - t00:.0f} s')
sys.exit(1 if False in RES else 0)
