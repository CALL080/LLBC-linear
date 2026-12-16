# Checks behind the step-by-step description of the two-sided key recovery on LLBC-128-128 (rounds 0 .. 2n+2):
#  (1) rank, over the 128 master-key bits, of the key bits guessed in the two outer rounds
#      (cells of (K_1 ^ RC_0) <<< 19 entering the active S2 cells of round 0, cells of (K_{2n+3} ^ RC_{2n+2}) <<< 3 entering the active S1 cells of round 2n+2);
#  (2) linear structures of the S-box components of the active cells (guesses that the statistic cannot tell apart).
#   python3 -I kr_rank_check.py <directory of llbc_ks.py (this directory)> <n> <alpha hex> ...
import sys
ref, n = sys.argv[1], int(sys.argv[2])
sys.path.insert(0, ref)
import llbc_ks as D
b1, b2 = 3, 19
M64 = (1 << 64) - 1
S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
def rol(x, k): k %= 64; return ((x << k) | (x >> (64 - k))) & M64 if k else x
def par(x): return bin(x).count('1') & 1
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
GM = D.G_matrix(64, 'msb')
def Gs(rows):
    out = []
    for b in range(64):
        v = 0
        for i in range(64):
            if GM[b] >> i & 1: v ^= rows[i]
        out.append(v)
    return out
R = 2 * n + 3
KS = [[1 << b for b in range(64)], [1 << (64 + b) for b in range(64)]]   # bit b of K_j as a mask over (K_0, K_1)
while len(KS) < R + 1: KS.append([p ^ q for p, q in zip(Gs(Gs(KS[-1])), KS[-2])])
def rank(forms):
    piv = {}
    for f in forms:
        for p, pm in piv.items():
            if f >> p & 1: f ^= pm
        if f:
            p = f.bit_length() - 1
            for q in list(piv):
                if piv[q] >> p & 1: piv[q] ^= f
            piv[p] = f
    return len(piv)
def lin_struct(T, a):   # nonzero d with a.T(x ^ d) ^ a.T(x) constant
    return [d for d in range(1, 16) if len(set(par(a & T[x ^ d]) ^ par(a & T[x]) for x in range(16))) == 1]
print(f'LLBC-128-128, rounds 0..{R - 1} ({R} rounds, n = {n}); plaintext side: K_1 (S2 cells of round 0); ciphertext side: K_{R} (S1 cells of round {R - 1})')
for a in sys.argv[3:]:
    g = int(a, 16)
    vA = sum(par(g & mixword(1 << i, 0)) << i for i in range(64)); vB = sum(par(g & mixword(0, 1 << i)) << i for i in range(64))
    cA = [i for i in range(16) if vA >> 4 * i & 15]; cB = [i for i in range(16) if vB >> 4 * i & 15]
    fP = [KS[1][(4 * i + t - b2) % 64] for i in cA for t in range(4)]
    fC = [KS[R][(4 * i + t - b1) % 64] for i in cB for t in range(4)]
    lsA = {i: lin_struct(S2, vA >> 4 * i & 15) for i in cA}; lsB = {i: lin_struct(S1, vB >> 4 * i & 15) for i in cB}
    # key bits that the statistic determines: in a cell with linear structures d, only the key cell modulo span(d); as linear forms over the master key,
    # keep the forms u.k for the u orthogonal to all d
    def eff(forms_of, cells, ls):
        out = []
        for i in cells:
            us = [u for u in range(1, 16) if all(par(u & d) == 0 for d in ls[i])]
            for u in us:
                f = 0
                for t in range(4):
                    if u >> t & 1: f ^= forms_of(i, t)
                out.append(f)
        return out
    eP = eff(lambda i, t: KS[1][(4 * i + t - b2) % 64], cA, lsA); eC = eff(lambda i, t: KS[R][(4 * i + t - b1) % 64], cB, lsB)
    print(f'{a}: weight(alpha) = {bin(g).count("1")}, S2 cells {len(cA)} {cA}, S1 cells {len(cB)} {cB}, guessed bits {len(fP) + len(fC)}, '
          f'rank over the master key: plaintext side {rank(fP)}, ciphertext side {rank(fC)}, together {rank(fP + fC)}')
    print(f'   S2 cells with linear structures (plaintext side): { {k: v for k, v in lsA.items() if v} }')
    print(f'   S1 cells with linear structures (ciphertext side): { {k: v for k, v in lsB.items() if v} }')
    print(f'   key bits determined by the statistic: plaintext side {rank(eP)}, ciphertext side {rank(eC)}, together {rank(eP + eC)} (rank over the master key)')
# all components
print('components with a linear structure: S1', [a for a in range(1, 16) if lin_struct(S1, a)], ' S2', [a for a in range(1, 16) if lin_struct(S2, a)])
