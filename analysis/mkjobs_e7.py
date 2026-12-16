# E7: accuracy of the product rule. Many independent keys, cores in rounds 1, 3, ... all in the best class, every other round key random.
#   python3 -I mkjobs_e7.py <out dir> <name> <alpha hex> <R>:<log2N>:<count> ...
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, name, alpha = sys.argv[1], sys.argv[2], int(sys.argv[3], 16)
rng = random.Random(20261217)
G = cl.groups(alpha); act = [m for m, (u, a, b) in enumerate(G) if a or b]
def best():
    ks = [rng.randrange(16) for _ in range(16)]
    for m in act:
        row = [abs(v) for v in cl.C[0][G[m][1]][G[m][2]]]; ks[m] = rng.choice([k for k in range(16) if row[k] == max(row)])
    return cl.khi_from_nibbles(ks)
jobs = []; pred = ['tag\tR\tlog2N\tpredicted corr (product of the cores, with sign)']
for spec in sys.argv[4:]:
    R, lg, cnt = (int(v) for v in spec.split(':'))
    for t in range(cnt):
        khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]
        c = 1.0; const = 0
        for i in range(1, R, 2): khi[i] = best(); c *= cl.corr_fixed(alpha, khi[i]); const ^= klo[i]
        for i in range(0, R, 2): const ^= khi[i]
        if cl.par(alpha & const): c = -c
        tag = f'{name}_r{R}_{t:02d}'
        jobs.append(f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
        pred.append(f'{tag}\t{R}\t{lg}\t{c:.6e}')
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(jobs) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write('\n'.join(pred) + '\n')
print(len(jobs), 'jobs')
