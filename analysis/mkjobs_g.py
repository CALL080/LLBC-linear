# Jobs for llbc_lin_g (general rotation amounts LLBC_B1, LLBC_B2): cores in rounds 1, 3, ...; every other round key random.
# Core keys: job t % 3 == 0 -> strongest of 300 sampled keys, 1 -> a random key with nonzero correlation, 2 -> a random key.
# Prediction = product of the exact core correlations (ring_tm.py) with the sign of the key constant.
#   python3 -I mkjobs_g.py <out dir> <name> <b1> <b2> <alpha hex> <R>:<log2N>:<count> ...
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ring_tm as tm
out, name, b1, b2, alpha = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5], 16)
def rol(x, k): return tm.roln(x, k, 64)
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
def par(x): return bin(x).count('1') & 1
vA = sum(par(alpha & mixword(1 << i, 0)) << i for i in range(64)); vB = sum(par(alpha & mixword(0, 1 << i)) << i for i in range(64))
def cc(k): num, den = tm.corr(16, b1, b2, 0, vB, vA, k); return num / den
rng = random.Random(20261218)
def ascent():
    k = rng.getrandbits(64); best = abs(cc(k)); improved = True
    while improved:
        improved = False
        for j in range(16):
            for v in range(16):
                kz = rol(k, b2); k2 = rol((kz & ~(15 << 4 * j)) | (v << 4 * j), 64 - b2); c = abs(cc(k2))
                if c > best: best, k, improved = c, k2, True
    return best, k
def pick(kind):
    if kind == 3: return max(ascent() for _ in range(int(os.environ.get('MK_RESTARTS', '6'))))[1]   # MK_KIND=3: strong key by coordinate ascent
    if kind == 0: return max((rng.getrandbits(64) for _ in range(300)), key=lambda k: abs(cc(k)))
    while True:
        k = rng.getrandbits(64)
        if kind == 2 or cc(k) != 0: return k
jobs = []; pred = ['tag\tR\tlog2N\tpredicted corr (product of the cores, with sign)']
for spec in sys.argv[6:]:
    R, lg, cnt = (int(v) for v in spec.split(':'))
    for t in range(cnt):
        khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]; c = 1.0; const = 0
        for i in range(1, R, 2): khi[i] = pick(int(os.environ['MK_KIND']) if 'MK_KIND' in os.environ else t % 3); c *= cc(khi[i]); const ^= klo[i]   # MK_KIND=2: all core keys random
        for i in range(0, R, 2): const ^= khi[i]
        if par(alpha & const): c = -c
        tag = f'{name}_r{R}_{t:02d}'
        jobs.append(f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
        pred.append(f'{tag}\t{R}\t{lg}\t{c:.6e}')
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(jobs) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write('\n'.join(pred) + '\n')
print(len(jobs), 'jobs')
