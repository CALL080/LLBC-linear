# Jobs for "llbc_fast kr" (general rotation amounts): one-sided key recovery on R = 2n+2 rounds, round 0 guessed,
# cores in rounds 2, 4, ..., 2n. All round keys random (mode rand) or the core keys chosen strong (mode best: best of
# several coordinate ascents). The guessed cells are the first <nguess> active S2 cells (0 = all, known plaintexts);
# the inputs of the other active S2 cells are fixed to 0 (chosen plaintexts).
# Prediction: exact fixed-key correlation of the approximation = product of the core correlations (ring_tm.py).
#   python3 -I mkjobs_kr_g.py <out dir> <name> <b1> <b2> <alpha hex> <n> <log2N> <keys> <nguess> <rand|best> [seed]
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ring_tm as tm
out, name, b1, b2, alpha, n, lg, nk, ng, mode = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5], 16), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]), int(sys.argv[9]), sys.argv[10]
rng = random.Random(int(sys.argv[11]) if len(sys.argv) > 11 else 20261215)
def rol(x, k): return tm.roln(x, k, 64)
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
def par(x): return bin(x).count('1') & 1
vA = sum(par(alpha & mixword(1 << i, 0)) << i for i in range(64)); vB = sum(par(alpha & mixword(0, 1 << i)) << i for i in range(64))
def cc(k): num, den = tm.corr(16, b1, b2, 0, vB, vA, k); return num / den
def ascent():
    k = rng.getrandbits(64); best = abs(cc(k)); improved = True
    while improved:
        improved = False
        for j in range(16):
            kz = rol(k, b2)
            for v in range(16):
                k2 = rol((kz & ~(15 << 4 * j)) | (v << 4 * j), 64 - b2); c = abs(cc(k2))
                if c > best: best, k, improved = c, k2, True; kz = rol(k, b2)
    return best, k
def strong(): return max(ascent() for _ in range(6))[1]
act = [j for j in range(16) if vA >> 4 * j & 15]; guess = act if ng == 0 else act[:ng]
gmask = sum(15 << 4 * j for j in guess); fix = sum(15 << 4 * j for j in act if j not in guess)
def pext(x, m):
    r = 0; t = 0
    for i in range(64):
        if m >> i & 1: r |= (x >> i & 1) << t; t += 1
    return r
R = 2 * n + 2; jobs = []; pred = ['tag\tR\tcores\tlog2N\tguessed bits\ttrue idx\texact |corr| of the approximation\tweight\tsignal/noise']
for t in range(nk):
    khi = [rng.getrandbits(64) for _ in range(R)]; klo = [rng.getrandbits(64) for _ in range(R)]; c = 1.0
    for i in range(2, R, 2):
        if mode == 'best': khi[i] = strong()
        c *= cc(khi[i])
    tag = f'{name}_{t:03d}'; w = -2 * math.log2(abs(c)) if c else float('inf')
    jobs.append(f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} {gmask:016x} {fix:016x} ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
    pred.append(f'{tag}\t{R}\t{n}\t{lg}\t{4 * len(guess)}\t{pext(rol(khi[0], b2), gmask):x}\t{abs(c):.6e}\t{w:.2f}\t{abs(c) * 2 ** (lg / 2):.2f}')
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(jobs) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write('\n'.join(pred) + '\n')
print(len(jobs), 'jobs; active S2 cells', act, 'guessed', guess, f'gmask {gmask:016x} fixmask {fix:016x}')
