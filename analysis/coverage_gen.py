# Per-key coverage for general rotation amounts: for random independent round keys, the best weight of an n-core approximation
# over the top masks of a core_gen.py table (by key-averaged weight) and their 16 cell rotations.
#   python3 -I coverage_gen.py <cores tsv> <b1> <b2> <masks used> <trials> [seed]
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ring_tm as tm
path, b1, b2, NM, NT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); rng = random.Random(int(sys.argv[6]) if len(sys.argv) > 6 else 1)
def rol(x, k): return tm.roln(x, k, 64)
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
def par(x): return bin(x).count('1') & 1
COLA = [mixword(1 << i, 0) for i in range(64)]; COLB = [mixword(0, 1 << i) for i in range(64)]
q, d = divmod((b2 - b1) % 64, 4); nl = 1 << (4 - d); nh = 1 << d
def per_cell(g):
    vA = sum(par(g & COLA[i]) << i for i in range(64)); vB = sum(par(g & COLB[i]) << i for i in range(64)); out = []
    for m in range(16):
        b = (vB >> 4 * m) & 15; a = (vA >> 4 * ((m + q) % 16)) & 15
        F = [[1 - 2 * tm.PAR[b & tm.S1[lo | hi << (4 - d)]] for hi in range(nh)] for lo in range(nl)]
        out.append([tm.mul([[1 - 2 * tm.PAR[a & tm.S2[(hp | lo << d) ^ kap]] for lo in range(nl)] for hp in range(nh)], F) for kap in range(16)])
    return out
def weight(PC, ks):
    P = PC[0][ks[0]]
    for m in range(1, 16): P = tm.mul(P, PC[m][ks[m]])
    t = abs(sum(P[i][i] for i in range(nh)))
    return 2 * (64 - math.log2(t)) if t else float('inf')
rows = []
for l in open(path):
    f = l.rstrip('\n').split('\t')
    if len(f) == 6 and f[3] not in ('inf', 'key-averaged weight (exact)'): rows.append((float(f[3]), int(f[0], 16)))
rows.sort(); masks = [g for _, g in rows[:NM]]; PCs = [per_cell(g) for g in masks]
print(f'rotations ({b1}, {b2}); {len(masks)} masks (key-averaged weight {rows[0][0]:.2f} .. {rows[len(masks) - 1][0]:.2f}) x 16 rotations; {NT} trials, independent round keys')
NMAX = 5; best = {n: [] for n in range(1, NMAX + 1)}
for t in range(NT):
    keys = [[rng.randrange(16) for _ in range(16)] for _ in range(NMAX)]; cur = {n: float('inf') for n in range(1, NMAX + 1)}
    for PC in PCs:
        for s in range(16):
            acc = 0.0
            for n in range(1, NMAX + 1):
                k = keys[n - 1]; acc += weight(PC, k[s:] + k[:s])
                if acc == float('inf'): break
                if acc < cur[n]: cur[n] = acc
    for n in cur: best[n].append(cur[n])
for n in range(1, NMAX + 1):
    v = sorted(best[n]); fin = [x for x in v if x < float('inf')]
    fr = lambda W: sum(1 for x in v if x <= W) / NT
    print(f'  n = {n} ({2 * n + 1} rounds): keys with some nonzero mask {len(fin) / NT:.3f}; best weight: min {v[0]:.1f}, 10% {v[NT // 10]:.1f}, median {v[NT // 2]:.1f}, 90% {v[9 * NT // 10]:.1f}; fraction with best <= 90: {fr(90):.3f}, <= 100: {fr(100):.3f}, <= 110: {fr(110):.3f}, <= 120: {fr(120):.3f}, <= 124: {fr(124):.3f}')
