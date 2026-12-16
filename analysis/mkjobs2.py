# Jobs for a strong-key mask over 3 / 5 / 7 / 9 rounds (active rounds 1, 3, ...; all other round keys random).
#   python -I mkjobs2.py <out dir> <name> <alpha hex>
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, name, alpha = sys.argv[1], sys.argv[2], int(sys.argv[3], 16)
rng = random.Random(20261214)
G = cl.groups(alpha); act = [m for m, (u, a, b) in enumerate(G) if a or b]
def pick(kind):
    ks = [rng.randrange(16) for _ in range(16)]
    for m in act:
        row = [abs(v) for v in cl.C[0][G[m][1]][G[m][2]]]
        ks[m] = rng.choice([k for k in range(16) if row[k] == max(row)])
    if kind == 'zero':
        m = rng.choice(act); row = cl.C[0][G[m][1]][G[m][2]]; ks[m] = rng.choice([k for k in range(16) if row[k] == 0])
    if kind == 'any':   # any key with nonzero correlation
        for m in act:
            row = cl.C[0][G[m][1]][G[m][2]]; ks[m] = rng.choice([k for k in range(16) if row[k]])
    return cl.khi_from_nibbles(ks)
def job(tag, R, lg, kinds):
    khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]
    for i, kd in zip(range(1, R, 2), kinds): khi[i] = pick(kd)
    c = 1.0; const = 0
    for i in range(1, R, 2): c *= cl.corr_fixed(alpha, khi[i]); const ^= klo[i]
    for i in range(0, R, 2): const ^= khi[i]
    if cl.par(alpha & const): c = -c
    return (f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)),
            f'{tag}\t{R}\t{"+".join(kinds)}\t{c:.6e}\t{2 * math.log2(abs(c)) if c else float("-inf"):.2f}')
B = 'best'
js = [job(f'{name}_r3', 3, 30, [B]), job(f'{name}_r5', 5, 32, [B, B]), job(f'{name}_r7', 7, 34, [B, B, B]), job(f'{name}_r7b', 7, 34, [B, B, B]),
      job(f'{name}_r7_any', 7, 36, [B, 'any', B]), job(f'{name}_r7_zero', 7, 36, [B, 'zero', B]), job(f'{name}_r9', 9, 40, [B, B, B, B])]
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(j for j, p in js) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write('tag\tR\tkey classes\tpredicted corr\tlog2 corr^2\n' + '\n'.join(p for j, p in js) + '\n')
print(cl.stats(alpha)); print(open(f'{out}/jobs_{name}_pred.tsv').read())
