# Key-recovery estimates with outer rounds for general rotation amounts (independent round keys).
#   rounds = (2n+1) approximation + 1 partial round on each side + f full rounds (f = 0, 1, 2; at most one per side)
# Partial round next to the approximation:  plaintext side guesses the key on the active S2 cells, ciphertext side on the active S1 cells.
# A partial round that follows a full round has both layers keyed: 4 (s1 + s2) bits.  A full round costs 64 key bits and
# the data are processed again for each of its 2^64 values.
#   python3 -I kr_outer_est.py <b1> <b2> <key bits> <rounds of the cipher> <alpha hex>:<n>:<weight> ...
# weight = weight used for the data (key-averaged ELP, or the bound W of a weak-key class).
import sys, math
from statistics import NormalDist
ND = NormalDist()
def delta(a, ps=0.9): return 2 * math.log2(ND.inv_cdf(ps) - ND.inv_cdf(2.0 ** (-a - 1)))
b1, b2, KB, RT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
M64 = (1 << 64) - 1
def rol(x, k): k %= 64; return ((x << k) | (x >> (64 - k))) & M64 if k else x
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
def par(x): return bin(x).count('1') & 1
import os
GE_ROUND = 1760.0; GE_ADD = 64 * 5.0          # one counter addition counted as a 64-bit adder (about 5 GE per bit)
GE_UPD = 128.0                                 # mask products and one counter update per text
if os.environ.get('UNIT') == 'round': GE_ADD = GE_UPD = GE_ROUND   # unit of the paper (since 12-15): every text processed in Step 2 and every addition in Step 3 = one round function
NMASK = int(os.environ.get('NMASK', '1'))      # number of masks used on the same data (one counter table, one transform and one final search per mask)
TR = 15.0 / 4 if os.environ.get('UNIT') == 'round' else 1.0   # additions per table entry and guessed bit: a 16 x 16 matrix of signs per cell = 15 additions per entry (as in llbc_kr2.c)
def l2add(a, b): return max(a, b) + math.log2(1 + 2.0 ** (-abs(a - b)))
# Linear structures: if a.S(x ^ d) ^ a.S(x) is constant for the d of a subspace of dimension t, the guesses k and k ^ d give statistics
# that differ only in sign, so the cell yields 4 - t key bits and its counter index needs 4 - t bits (12-15).
S1T = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2T = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
def lsdim(T, a): return int(math.log2(1 + sum(1 for d in range(1, 16) if len(set(par(a & T[x ^ d]) ^ par(a & T[x]) for x in range(16))) == 1)))
print(f'rotations ({b1}, {b2}), key {KB} bits, {RT} rounds, {NMASK} mask(s); T in encryptions of the attacked rounds (1 round = 1760 GE, 1 text in Step 2 = {GE_UPD:.0f} GE, 1 addition = {GE_ADD:.0f} GE, {TR} additions per entry and guessed bit)')
print('mask n weight | S2 cells, S1 cells, bits of L read by the active cells | f rounds  guessed bits  advantage  D  T(data)  T(transform)  T  M(counters)  ok')
for spec in sys.argv[5:]:
    a, n, w = spec.split(':'); g = int(a, 16); n = int(n); w = float(w)
    vA = sum(par(g & mixword(1 << i, 0)) << i for i in range(64)); vB = sum(par(g & mixword(0, 1 << i)) << i for i in range(64))
    cA = [i for i in range(16) if vA >> 4 * i & 15]; cB = [i for i in range(16) if vB >> 4 * i & 15]; s2, s1 = len(cA), len(cB)
    bits = set((4 * i + t - b2) % 64 for i in cA for t in range(4)) | set((4 * i + t - b1) % 64 for i in cB for t in range(4))
    kP = sum(4 - lsdim(S2T, vA >> 4 * i & 15) for i in cA)   # key bits the statistic can determine in the active S2 cells
    kC = sum(4 - lsdim(S1T, vB >> 4 * i & 15) for i in cB)   # ... in the active S1 cells
    print(f'  {a}: weight(alpha) = {bin(g).count("1")}; distinguishable key bits: S2 cells {kP} of {4 * s2}, S1 cells {kC} of {4 * s1}')
    for f in (0, 1, 2):
        R = 2 * n + 3 + f
        if f == 0: kp = kP + kC
        elif f == 1: kp = (kP + kC) + min(kP, kC)               # full round on the side with more keyed bits in the plain partial round
        else: kp = 2 * (kP + kC)
        kb = kp + 64 * f
        for adv in sorted(set([kb, min(kb, 64), min(kb, 16)]), reverse=True):
            D = w + delta(adv)
            tdata = D + 64 * f + math.log2((f * GE_ROUND + NMASK * GE_UPD) / (R * GE_ROUND)) if os.environ.get('UNIT') == 'round' else D + 64 * f + (math.log2(f / R) if f else math.log2(GE_UPD / (R * GE_ROUND)))   # f full rounds and one counter update per text and mask
            ttr = 64 * f + math.log2(NMASK * TR * kp) + kp + math.log2(GE_ADD / (R * GE_ROUND))
            trem = KB - adv + math.log2(NMASK)
            T = l2add(l2add(tdata, ttr), trem)
            ok = 'yes' if (D <= 128 and T < KB and kb <= KB) else 'NO'
            print(f'{a} {n} {w:.1f} | {s2}, {s1}, {len(bits)} | {f} {R:2d}  {kb:3d}  {adv:3d}  2^{D:.1f}  2^{tdata:.1f}  2^{ttr:.1f}  2^{T:.1f}  2^{kp}  {ok}')
