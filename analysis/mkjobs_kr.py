# Jobs for llbc_kr: key recovery on 1 + (2n+1) rounds (round 0 guessed; cores in rounds 2, 4, ..., 2n with best-class keys).
#   python -I mkjobs_kr.py <out dir> <name> <alpha hex> <spec> ...      spec = n:log2N  (two structures per spec)
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, name, alpha = sys.argv[1], sys.argv[2], int(sys.argv[3], 16)
rng = random.Random(20261215)
G = cl.groups(alpha); act = [m for m, (u, a, b) in enumerate(G) if a or b]
def best_key():
    ks = [rng.randrange(16) for _ in range(16)]
    for m in act:
        row = [abs(v) for v in cl.C[0][G[m][1]][G[m][2]]]
        ks[m] = rng.choice([k for k in range(16) if row[k] == max(row)])
    return cl.khi_from_nibbles(ks)
def row(a, b, k): return [cl.PAR[a & cl.S2[x ^ k]] ^ cl.PAR[b & cl.S1[x]] for x in range(16)]
def eqclass(a, b, k):   # key nibbles that give the same statistic up to sign
    r = row(a, b, k); return [k2 for k2 in range(16) if row(a, b, k2) == r or row(a, b, k2) == [1 ^ v for v in r]]
jobs = []; info = ['tag\tR\tcores\tlog2N\tguessed groups\ttrue idx\tpredicted |corr|\tsignal/noise\tequivalent keys per group (class sizes)\tdistinguishable key bits']
for spec in sys.argv[4:]:
    n, lg = (int(v) for v in spec.split(':')); R = 2 * n + 2
    khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]
    c = 1.0
    for i in range(2, R, 2): khi[i] = best_key(); c *= cl.corr_fixed(alpha, khi[i])
    k0 = cl.key_nibbles(khi[0])
    h = (len(act) + 1) // 2
    for s, gs in (('A', act[:h]), ('B', act[len(act) - h:])):
        xmask = cl.M64
        for m in act:
            if m not in gs: xmask &= ~(15 << (4 * m))
        tidx = sum(k0[m] << (4 * j) for j, m in enumerate(gs))
        cls = [len(eqclass(G[m][1], G[m][2], k0[m])) for m in gs]
        tag = f'{name}_r{R}{s}'
        jobs.append(f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} {xmask:016x} {len(gs)} ' + ' '.join(f'{m} {G[m][1]:x} {G[m][2]:x}' for m in gs)
                    + ' ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
        info.append(f'{tag}\t{R}\t{n}\t{lg}\t{",".join(map(str, gs))}\t{tidx:0{len(gs)}x}\t{abs(c):.6e}\t{abs(c) * 2 ** (lg / 2):.1f}\t{",".join(map(str, cls))}\t{sum(4 - math.log2(v) for v in cls):.0f}')
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(jobs) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write('\n'.join(info) + '\n')
print('\n'.join(info))
