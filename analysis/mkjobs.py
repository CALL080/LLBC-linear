# Make measurement jobs for llbc_lin and the predicted correlations (exact product formula of core_lib).
#   python3 -I mkjobs.py <out dir> <alpha hex>
# Type 0(10)^n: plaintext mask (alpha, 0), ciphertext mask (0, alpha); active rounds 1, 3, ... (0-indexed).
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, alpha = sys.argv[1], int(sys.argv[2], 16)
rng = random.Random(20261213)
G = cl.groups(alpha)
def pick(kind):
    """K_hi of an active round. kind: best / weak (smallest nonzero) / zero (one group zero, others best) / rand"""
    ks = [rng.randrange(16) for _ in range(16)]
    if kind == 'rand': return cl.khi_from_nibbles(ks)
    act = [m for m, (u, a, b) in enumerate(G) if a or b]
    for m in act:
        row = [abs(v) for v in cl.C[0][G[m][1]][G[m][2]]]
        tgt = max(row) if kind in ('best', 'zero') else min(v for v in row if v)
        ks[m] = rng.choice([k for k in range(16) if row[k] == tgt])
    if kind == 'zero':
        m = rng.choice(act); row = cl.C[0][G[m][1]][G[m][2]]; ks[m] = rng.choice([k for k in range(16) if row[k] == 0])
    return cl.khi_from_nibbles(ks)
def job(tag, R, lg, kinds, a=alpha):
    khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]
    for i, kd in zip(range(1, R, 2), kinds): khi[i] = pick(kd)
    c = 1.0; const = 0
    for i in range(1, R, 2): c *= cl.corr_fixed(a, khi[i]); const ^= klo[i]
    for i in range(0, R, 2): const ^= khi[i]
    if cl.par(a & const): c = -c
    seed = rng.randrange(1, 10 ** 9)
    return (f'{tag} {R} {lg} {seed} {a:016x} ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)), f'{tag}\t{R}\t{"+".join(kinds)}\t{c:.6e}')
jobs3 = [job('r3_best', 3, 32, ['best']), job('r3_best2', 3, 32, ['best']), job('r3_weak', 3, 34, ['weak']), job('r3_zero', 3, 32, ['zero']),
         job('r3_rand1', 3, 32, ['rand']), job('r3_rand2', 3, 32, ['rand']), job('r3_otheralpha', 3, 32, ['best'], a=rng.getrandbits(64))]
jobs5 = [job('r5_best_best', 5, 40, ['best', 'best']), job('r5_best_zero', 5, 40, ['best', 'zero']),
         job('r5_best_best2', 5, 40, ['best', 'best']), job('r5_rand_rand', 5, 40, ['rand', 'rand'])]
for name, js in (('jobs3', jobs3), ('jobs5', jobs5)):
    open(f'{out}/{name}.txt', 'w', newline='\n').write('\n'.join(j for j, p in js) + '\n')
    open(f'{out}/{name}_pred.tsv', 'w', newline='\n').write('tag\tR\tkey classes\tpredicted corr\n' + '\n'.join(p for j, p in js) + '\n')
# test vectors for the C program (round function of core_lib.py; measure/check_tv.py checks them with a second implementation)
tv = []
for t in range(8):
    R = rng.choice([1, 3, 5, 8]); L, Rr = rng.getrandbits(64), rng.getrandbits(64)
    khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]
    l, r = L, Rr
    for i in range(R): l, r = cl.round_fn(l, r, khi[i], klo[i])
    tv.append((R, L, Rr, khi, klo, l, r))
open(f'{out}/tv.txt', 'w', newline='\n').write('\n'.join(
    f'{R} {L:016x} {Rr:016x} ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)) + f' = {l:016x} {r:016x}' for (R, L, Rr, khi, klo, l, r) in tv) + '\n')
for name in ('jobs3', 'jobs5'): print(open(f'{out}/{name}_pred.tsv').read())
