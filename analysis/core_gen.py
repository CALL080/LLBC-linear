# Cores (rounds with zero input mask) for general rotation amounts (b1, b2), used both before the S-boxes and in MixWord
# (figures' order: ML = S2 output). Step 1: SAT enumeration of the output masks g of F whose (vA, vB) = MixWord^T(g) has at most
# LIM active S-box cells (orbits under cell rotation). Step 2: exact evaluation with the ring transfer matrices of ring_tm.py:
# key-averaged weight of the squared correlation (exact), fraction of random keys with nonzero correlation (sample), best key found
# (sample + coordinate ascent; a lower bound on the best correlation, not a proven maximum).
#   python3 -I core_gen.py <solver> <tmp dir> <out tsv> <b1> <b2> <LIM> <max orbits per number of cells> [keys sampled]
import sys, os, math, random, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ring_tm as tm
solver, tmp, outp, b1, b2, LIM, MAXO = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
NKEY = int(sys.argv[8]) if len(sys.argv) > 8 else 1000
M64 = (1 << 64) - 1
def rol(x, k): return tm.roln(x, k, 64)
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
COLA = [mixword(1 << i, 0) for i in range(64)]; COLB = [mixword(0, 1 << i) for i in range(64)]
def par(x): return bin(x).count('1') & 1
def mwT(g): return sum(par(g & COLA[i]) << i for i in range(64)), sum(par(g & COLB[i]) << i for i in range(64))
def cells(v): return [i for i in range(16) if (v >> 4 * i) & 15]
# ---------- step 1: CNF ----------
nv = [64]; cls = []
def new(): nv[0] += 1; return nv[0]
def xor_of(bits):
    acc = bits[0]
    for x in bits[1:]:
        z = new(); cls.extend(([-z, acc, x], [z, -acc, x], [z, acc, -x], [-z, -acc, -x])); acc = z
    return acc
act = []
for COL in (COLA, COLB):
    outs = [xor_of([b + 1 for b in range(64) if COL[i] >> b & 1]) for i in range(64)]
    for c in range(16):
        t = new(); act.append(t)
        for o in outs[4 * c:4 * c + 4]: cls.append([-o, t])
        cls.append([-t] + outs[4 * c:4 * c + 4])
cls.append(list(range(1, 65)))
# necessary for a nonzero correlation with zero input mask: an active cell shares input bits with an active cell of the other layer
# (act[j] = S2 cell j, act[16 + m] = S1 cell m; S2 cell m + q reads the top d bits of z-cell m - 1 and the low 4 - d bits of z-cell m)
q0, d0 = divmod((b2 - b1) % 64, 4)
for m in range(16):
    if d0 == 0: cls.append([-act[16 + m], act[(m + q0) % 16]]); cls.append([act[16 + m], -act[(m + q0) % 16]])
    else: cls.append([-act[16 + m], act[(m + q0) % 16], act[(m + 1 + q0) % 16]]); cls.append([-act[(m + q0) % 16], act[16 + (m - 1) % 16], act[16 + m]])
K = LIM + 1; prev = None
for x in act:
    cur = [new() for _ in range(K)]; cls.append([-x, cur[0]])
    if prev:
        for j in range(K): cls.append([-prev[j], cur[j]])
        for j in range(1, K): cls.append([-x, -prev[j - 1], cur[j]])
        cls.append([-cur[0], prev[0], x])                    # reverse direction, so that cnt[j] is exactly "at least j + 1"
        for j in range(1, K): cls.append([-cur[j], prev[j], x]); cls.append([-cur[j], prev[j], prev[j - 1]])
    else:
        cls.append([-cur[0], x])
        for j in range(1, K): cls.append([-cur[j]])
    prev = cur
cnt = prev
def solve(units):
    path = f'{tmp}/core_gen_{b1}_{b2}.cnf'
    with open(path, 'w') as f:
        f.write(f'p cnf {nv[0]} {len(cls) + len(units)}\n'); f.write(''.join(' '.join(map(str, c)) + ' 0\n' for c in cls)); f.write(''.join(f'{u} 0\n' for u in units))
    r = subprocess.run([solver, '-q', path], capture_output=True, text=True)
    if r.returncode != 10: assert r.returncode == 20; return None
    g = 0
    for l in r.stdout.splitlines():
        if l.startswith('v'):
            for tok in l.split()[1:]:
                v = int(tok)
                if 0 < v <= 64: g |= 1 << (v - 1)
    return g
# ---------- step 2: exact evaluation ----------
q, d = divmod((b2 - b1) % 64, 4); nl = 1 << (4 - d); nh = 1 << d
def kron(A, B): return [[A[r1][c1] * B[r2][c2] for c1 in range(len(A[0])) for c2 in range(len(B[0]))] for r1 in range(len(A)) for r2 in range(len(B))]
def per_cell(vA, vB):
    """for each ring position m: the 16 matrices M_m(kappa) = G_m(kappa) F_m"""
    out = []
    for m in range(16):
        b = (vB >> 4 * m) & 15; a = (vA >> 4 * ((m + q) % 16)) & 15
        F = [[1 - 2 * tm.PAR[b & tm.S1[lo | hi << (4 - d)]] for hi in range(nh)] for lo in range(nl)]
        out.append([tm.mul([[1 - 2 * tm.PAR[a & tm.S2[(hp | lo << d) ^ kap]] for lo in range(nl)] for hp in range(nh)], F) for kap in range(16)])
    return out
def trace_for(PC, ks):
    P = PC[0][ks[0]]
    for m in range(1, 16): P = tm.mul(P, PC[m][ks[m]])
    return sum(P[i][i] for i in range(nh))
def evaluate(g, rng):
    vA, vB = mwT(g); PC = per_cell(vA, vB)
    T = None                                         # key average of c^2: trace of the product of the averaged Kronecker squares
    for m in range(16):
        A = [[sum(col) for col in zip(*rows)] for rows in zip(*[kron(M, M) for M in PC[m]])]   # sum over the 16 key cells
        T = A if T is None else tm.mul(T, A)
    tr = sum(T[i][i] for i in range(nh * nh)); avg = (16 * 256) ** 16
    wavg = math.log2(avg) - math.log2(tr) if tr > 0 else float('inf')
    nz = 0; best = 0; bestk = None
    for rep in range(NKEY):
        ks = [rng.randrange(16) for _ in range(16)]; v = abs(trace_for(PC, ks)); nz += v != 0
        if v > best: best, bestk = v, ks
    if bestk is not None:                            # coordinate ascent from the best sampled key
        improved = True
        while improved:
            improved = False
            for m in range(16):
                for kap in range(16):
                    ks = bestk[:m] + [kap] + bestk[m + 1:]; v = abs(trace_for(PC, ks))
                    if v > best: best, bestk, improved = v, ks, True
    wbest = 2 * (64 - math.log2(best)) if best else float('inf')
    return len(cells(vA)), len(cells(vB)), wavg, nz, wbest
if __name__ == '__main__':
    os.makedirs(tmp, exist_ok=True); rng = random.Random(20261214); block = []; found = {}
    with open(outp, 'w') as f:
        f.write(f'# rotations ({b1}, {b2}), d = {d}; weights are -log2 of the squared correlation; {NKEY} random keys per mask\n')
        f.write('g\tactive S2 cells\tactive S1 cells\tkey-averaged weight (exact)\tkeys with nonzero correlation (of the sample)\tbest weight found\n')
    for W in range(1, LIM + 1):
        n = 0; cut = False
        while True:
            g = solve([-cnt[W]] + ([cnt[W - 1]] if W >= 1 else []) + [u for u in block])   # exactly W active cells
            if g is None: break
            orbit = sorted({rol(g, 4 * s) for s in range(16)}); rep = orbit[0]
            for h in orbit: cls.append([-(i + 1) if h >> i & 1 else (i + 1) for i in range(64)])
            a, b, wavg, nz, wbest = evaluate(rep, rng); assert a + b == W, (a, b, W)
            with open(outp, 'a') as f: f.write(f'{rep:016x}\t{a}\t{b}\t{wavg:.2f}\t{nz}\t{wbest:.2f}\n')
            n += 1
            if n >= MAXO: cut = True; break
        found[W] = (n, cut)
        if n: print(f'active cells {W}: {n} orbits' + (' (stopped at the limit, more exist)' if cut else ' (all)'), flush=True)
    print('done')
