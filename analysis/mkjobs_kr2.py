# Jobs for llbc_kr2: two-sided key recovery on 1 + (2n+1) + 1 rounds (cores in rounds 2, 4, ..., 2n with best-class keys, all other round keys random).
#   python3 -I mkjobs_kr2.py <out dir> <name> <alpha hex> <n> <log2N> <gx> <gy>      gx / gy = number of guessed groups on the plaintext / ciphertext side
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, name, alpha = sys.argv[1], sys.argv[2], int(sys.argv[3], 16)
n, lg, gx, gy = (int(v) for v in sys.argv[4:8])
rng = random.Random(20261216)
G = cl.groups(alpha); act = [m for m, (u, a, b) in enumerate(G) if a or b]; R = 2 * n + 3
khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]
c = 1.0
for i in range(2, R - 1, 2):
    ks = [rng.randrange(16) for _ in range(16)]
    for m in act:
        row = [abs(v) for v in cl.C[0][G[m][1]][G[m][2]]]; ks[m] = rng.choice([k for k in range(16) if row[k] == max(row)])
    khi[i] = cl.khi_from_nibbles(ks); c *= cl.corr_fixed(alpha, khi[i])
GX = act[:gx]; GY = act[len(act) - gy:]
xmask = cl.M64; yzero = 0
for m in act:
    if m not in GX: xmask &= ~(15 << (4 * m))
    if m not in GY: yzero |= 15 << (4 * m)
k0 = cl.key_nibbles(khi[0]); k1 = cl.key_nibbles(khi[R - 1])
tidx = sum(k0[m] << (4 * j) for j, m in enumerate(GX)) | sum(k1[m] << (4 * (gx + j)) for j, m in enumerate(GY))
used = lg - 4 * (len(act) - gy)
trip = lambda gs: ' '.join(f'{m} {G[m][1]:x} {G[m][2]:x}' for m in gs)
job = (f'{name} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} {xmask:016x} {yzero:016x} {gx} {trip(GX)} {gy} {trip(GY)} '
       + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write(job + '\n')
info = (f'tag\tR\tcores\tlog2N\tlog2 used data (expected)\tguessed groups x\tguessed groups y\ttrue idx\tpredicted |corr|\tsignal/noise\n'
        f'{name}\t{R}\t{n}\t{lg}\t{used}\t{",".join(map(str, GX))}\t{",".join(map(str, GY))}\t{tidx:0{gx + gy}x}\t{abs(c):.6e}\t{abs(c) * 2 ** (used / 2):.1f}\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write(info); print(info)
