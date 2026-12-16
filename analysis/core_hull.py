# One-round "core" of the iterative linear trail of LLBC (figure order: ML = S2 output).
# Exact sum over the S-box input masks inside one round (key-averaged potential), for a given F-output mask alpha.
import math, sys
S1 = [0x4,0x7,0x5,0x1,0xC,0xB,0xD,0x8,0xE,0xF,0x6,0x3,0xA,0x9,0x2,0x0]
S2 = [0xE,0xC,0x8,0x4,0xB,0xD,0x1,0x5,0xF,0x3,0xA,0x2,0x9,0x7,0x0,0x6]
M64 = (1 << 64) - 1
rol = lambda x, k: ((x << k) | (x >> (64 - k))) & M64
par = lambda x: bin(x).count('1') & 1
def mixword(ML, MR, c=(3, 19, 3, 19)):
    m1 = MR ^ ML; m2 = rol(m1, c[0]) ^ ML; m3 = rol(m2, c[1]) ^ m1; m4 = rol(m3, c[2]) ^ m2; m5 = rol(m4, c[3]) ^ m3
    return m4 ^ m5
colA = [mixword(1 << i, 0) for i in range(64)]; colB = [mixword(0, 1 << i) for i in range(64)]
def c2(S, u, v):   # squared correlation
    w = sum(1 - 2 * (par(u & x) ^ par(v & S[x])) for x in range(16)); return (w / 16.0) ** 2
C2 = {id(S): [[c2(S, u, v) for v in range(16)] for u in range(16)] for S in (S1, S2)}
nib = lambda x, j: (x >> (4 * j)) & 15
def core(alpha):
    vA = sum(par(alpha & colA[i]) << i for i in range(64)); vB = sum(par(alpha & colB[i]) << i for i in range(64))
    # condition (uA >>> 19) ^ (uB >>> 3) = 0  ->  uB = uA >>> 16: nibble j of uB = nibble j+4 of uA
    hull = 1.0; best = 1.0; ntr = 1
    for m in range(16):            # nibble m of uA: S2 at position m, S1 at position m-4
        a, b = nib(vA, m), nib(vB, (m - 4) % 16)
        terms = [C2[id(S2)][x][a] * C2[id(S1)][x][b] for x in range(16)]
        hull *= sum(terms); best *= max(terms); ntr *= sum(1 for t in terms if t > 0)
    act = sum(1 for m in range(16) if nib(vA, m)) + sum(1 for m in range(16) if nib(vB, m))
    return vA, vB, act, best, hull, ntr
for a in [int(x, 16) for x in sys.argv[1:]]:
    vA, vB, act, best, hull, ntr = core(a)
    if best == 0: print(f'{a:016x}: no trail with zero input mask'); continue
    print(f'{a:016x}: vA={vA:016x} vB={vB:016x} active S-boxes={act} best single trail weight={-math.log2(best):.2f} '
          f'trails={ntr} hull weight={-math.log2(hull):.3f}')
