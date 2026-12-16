# Direct check of the ring transfer-matrix formula on the 64-bit round function with general rotation amounts (b1, b2):
# Monte Carlo correlation of g.F_k(L) over random L (figures' order, MixWord with the same (b1, b2)) against ring_tm.corr,
# and the distribution of the exact weight over random keys.
#   python3 -I tm_check.py <b1> <b2> <g hex> <log2 samples> [keys for the distribution]
import sys, os, math, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ring_tm as tm
b1, b2, g, LG = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3], 16), int(sys.argv[4]); NK = int(sys.argv[5]) if len(sys.argv) > 5 else 2000
def rol(x, k): return tm.roln(x, k, 64)
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
def par(x): return bin(x).count('1') & 1
vA = sum(par(g & mixword(1 << i, 0)) << i for i in range(64)); vB = sum(par(g & mixword(0, 1 << i)) << i for i in range(64))
rng = random.Random(5)
for _ in range(200):
    ML, MR = rng.getrandbits(64), rng.getrandbits(64); assert par(g & mixword(ML, MR)) == par(vA & ML) ^ par(vB & MR)
def exact(k): num, den = tm.corr(16, b1, b2, 0, vB, vA, k); return num / den
# distribution over random keys
ws = []; keys = []
for _ in range(NK):
    k = rng.getrandbits(64); c = exact(k); keys.append((abs(c), k))
    if c: ws.append(-2 * math.log2(abs(c)))
ws.sort(); keys.sort(reverse=True)
print(f'rotations ({b1}, {b2}), g = {g:016x}: S2 cells {sum(1 for i in range(16) if vA >> 4 * i & 15)}, S1 cells {sum(1 for i in range(16) if vB >> 4 * i & 15)}')
print(f'  nonzero for {len(ws)} of {NK} random keys; weight of c^2 among them: min {ws[0]:.2f}, 10% {ws[len(ws) // 10]:.2f}, median {ws[len(ws) // 2]:.2f}, 90% {ws[9 * len(ws) // 10]:.2f}, max {ws[-1]:.2f}')
print(f'  key average of c^2 over the sample: weight {-math.log2(sum(c * c for c, _ in keys) / NK):.2f}')
# Monte Carlo with numpy
P1 = np.array([[par(b & tm.S1[u]) for u in range(16)] for b in range(16)], dtype=np.uint8); P2 = np.array([[par(a & tm.S2[u]) for u in range(16)] for a in range(16)], dtype=np.uint8)
def nrol(x, k): return (x << np.uint64(k)) | (x >> np.uint64(64 - k))
def measure(k, N):
    gen = np.random.default_rng(int(os.environ.get('TM_SEED', 12345))); s = 0; CH = 1 << 22
    for _ in range(N // CH):
        L = gen.integers(0, 1 << 64, size=CH, dtype=np.uint64, endpoint=False); x1 = nrol(L, b1); x2 = nrol(L ^ np.uint64(k), b2); p = np.zeros(CH, dtype=np.uint8)
        for i in range(16):
            b = vB >> 4 * i & 15; a = vA >> 4 * i & 15
            if b: p ^= P1[b][((x1 >> np.uint64(4 * i)) & np.uint64(15)).astype(np.intp)]
            if a: p ^= P2[a][((x2 >> np.uint64(4 * i)) & np.uint64(15)).astype(np.intp)]
        s += CH - 2 * int(p.sum())
    return s / N
N = 1 << LG
if len(sys.argv) > 6:   # measure only the given key
    k = int(sys.argv[6], 16); e = exact(k); m = measure(k, N); print(f'  key {k:016x}: exact {e:+.4e}, measured {m:+.4e} (2^{LG} samples, seed {os.environ.get("TM_SEED", 12345)}, noise {N ** -0.5:.1e})'); sys.exit(0)
zero = [k for c, k in keys if c == 0]
for name, k in (('strongest sampled key', keys[0][1]), ('median nonzero key', keys[len(ws) // 2][1]), ('zero key', zero[0] if zero else None)):
    if k is None: continue
    e = exact(k); m = measure(k, N); print(f'  {name} {k:016x}: exact {e:+.4e}, measured {m:+.4e} (2^{LG} samples, noise {N ** -0.5:.1e}), ratio {m / e if e else float("nan"):.3f}')
