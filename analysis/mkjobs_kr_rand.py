# E13: the key-averaged ("conventional") key recovery run on RANDOM keys. 1 + (2n+1) rounds, round 0 guessed, every round key random
# (the core keys in rounds 2, 4, ... are NOT chosen). Structure A only (first half of the active groups).
# The prediction column is the exact fixed-key correlation of the distinguisher (0 for most keys).
#   python3 -I mkjobs_kr_rand.py <out dir> <name> <alpha hex> <n> <log2N> <number of keys>
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, name, alpha, n, lg, cnt = sys.argv[1], sys.argv[2], int(sys.argv[3], 16), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = random.Random(20261219)
G = cl.groups(alpha); act = [m for m, (u, a, b) in enumerate(G) if a or b]; R = 2 * n + 2
h = (len(act) + 1) // 2; gs = act[:h]
xmask = cl.M64
for m in act:
    if m not in gs: xmask &= ~(15 << (4 * m))
a, fr, mean, best = cl.stats(alpha)
print(f'alpha {alpha:016x}: {a} active groups, key fraction 2^-{-math.log2(fr):.2f} per core, key-averaged weight {mean:.2f} per core, best key {best:.2f}; R = {R}, guessed groups {gs}, N = 2^{lg}')
jobs = []; info = ['tag\tR\tcores\tlog2N\ttrue idx\texact corr of the distinguisher (abs)\tweight of corr^2\tsignal/noise']
for t in range(cnt):
    khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]; c = 1.0
    for i in range(2, R, 2): c *= cl.corr_fixed(alpha, khi[i])
    k0 = cl.key_nibbles(khi[0]); tidx = sum(k0[m] << (4 * j) for j, m in enumerate(gs)); tag = f'{name}_{t:03d}'
    jobs.append(f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} {xmask:016x} {len(gs)} ' + ' '.join(f'{m} {G[m][1]:x} {G[m][2]:x}' for m in gs)
                + ' ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
    info.append(f'{tag}\t{R}\t{n}\t{lg}\t{tidx:0{len(gs)}x}\t{abs(c):.6e}\t' + (f'{-2 * math.log2(abs(c)):.2f}' if c else 'inf') + f'\t{abs(c) * 2 ** (lg / 2):.1f}')
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(jobs) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write('\n'.join(info) + '\n')
nz = [l.split('\t') for l in info[1:] if l.split('\t')[6] != 'inf']
print(f'{cnt} keys; nonzero correlation for {len(nz)}: weights ' + ' '.join(sorted((x[6] for x in nz), key=float)))
