# Per-key behaviour of the core masks: for random keys, the best mask of the list (and the sum over the list) for n active rounds.
#   python3 -I perkey_mc.py <cores tsv> <directory of llbc_ks.py (this directory)> <keys> <out prefix>
# Key models: 'indep' = independent uniform round keys; 'ks' = LLBC-128-128 key schedule K_{j+2} = G^2(K_{j+1}) ^ K_j (round constants 0),
# active rounds use K_hi = K_{j0+1}, K_{j0+3}, ... (j0 = 1: the distinguisher starts at the second round of the cipher).
import sys, os, math, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
cores, ref, NK, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
sys.path.insert(0, ref)
import llbc_ks as D
GM = D.G_matrix(64, 'msb')
def Gv(x):
    o = 0
    for b in range(64):
        if bin(GM[b] & x).count('1') & 1: o |= 1 << b
    return o
base = [int(l.split('\t')[0], 16) for l in open(cores).read().splitlines()[1:]]
P0 = np.array([[a * 16 + b for (_, a, b) in cl.groups(g)] for g in base], dtype=np.uint8)          # pair index per group
P = np.concatenate([np.roll(P0, j, axis=1) for j in range(16)])                                     # rotations by 4j bits
masks = [cl.rol(g, 4 * j) for j in range(16) for g in base]
assert all(P[i].tolist() == [a * 16 + b for (_, a, b) in cl.groups(masks[i])] for i in random.Random(1).sample(range(len(masks)), 200))
LW = np.full((256, 16), -np.inf, dtype=np.float32)
for a in range(16):
    for b in range(16):
        for k in range(16):
            v = cl.C[0][a][b][k]
            if v: LW[a * 16 + b, k] = 2 * math.log2(abs(v) / 16.0)
print('masks:', len(masks), flush=True)
rng = random.Random(77)
def keys_indep(n): return [rng.getrandbits(64) for _ in range(n)]
# LLBC_RC = none | lo | hi (position of the 32-bit round constant), LLBC_J0 = first core round (cores in rounds J0, J0+2, ...);
# the S2 side of round r is keyed by K_{r+1} ^ RC_r.
RCPOS = os.environ.get('LLBC_RC', 'none'); J0 = int(os.environ.get('LLBC_J0', '1'))
def RC(t):
    if RCPOS == 'none': return 0
    v = 0x243F6A88; t %= 32; v = ((v << t) | (v >> (32 - t))) & 0xFFFFFFFF if t else v
    return v if RCPOS == 'lo' else v << 32
def keys_ks(n):
    K = [rng.getrandbits(64), rng.getrandbits(64)]
    while len(K) < J0 + 2 * n + 1: K.append(Gv(Gv(K[-1])) ^ K[-2] ^ RC(len(K) - 2))
    return [K[J0 + 1 + 2 * i] ^ RC(J0 + 2 * i) for i in range(n)]
def q(xs, ps=(0.05, 0.25, 0.5, 0.75, 0.95)):
    xs = sorted(xs); return ' '.join('%.1f' % xs[min(len(xs) - 1, int(p * len(xs)))] for p in ps)
with open(out + '.tsv', 'w', newline='\n') as o:
    o.write('model\tn\tkey\tmasks with nonzero correlation\tbest weight\tbest mask\tcapacity weight (sum over the list)\n')
    MODELS = os.environ.get('LLBC_MODELS', 'indep,ks').split(','); NSL = [int(v) for v in os.environ.get('LLBC_NS', '2,3,4,5').split(',')]
    for model, kf in [mf for mf in (('indep', keys_indep), ('ks', keys_ks)) if mf[0] in MODELS]:
        for n in NSL:
            best = []; cnt = []; cap = []
            for t in range(NK):
                khis = kf(n); tot = np.zeros(len(masks), dtype=np.float32)
                for khi in khis:
                    kn = cl.key_nibbles(khi)
                    for m in range(16): tot += LW[P[:, m], kn[m]]
                fin = np.isfinite(tot); c = int(fin.sum()); i = int(np.argmax(tot))
                bw = -float(tot[i]) if c else float('inf')
                cw = -float(np.log2(np.sum(np.exp2(tot[fin].astype(np.float64))))) if c else float('inf')
                best.append(bw); cnt.append(c); cap.append(cw)
                o.write(f'{model}\t{n}\t{t}\t{c}\t{bw:.2f}\t{masks[i]:016x}\t{cw:.2f}\n')
            o.flush()
            cov = sum(1 for c in cnt if c) / NK
            print(f'{model} n={n}: keys with some nonzero mask {cov:.3f}; nonzero masks per key (mean) {sum(cnt) / NK:.3g}; '
                  f'best weight quantiles 5/25/50/75/95%: {q(best)}; capacity weight: {q(cap)}', flush=True)
