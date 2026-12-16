# Key-averaged ("conventional") versus fixed-key key-recovery scenarios, from the distribution over keys of the weight
# w_k = -log2(correlation^2) of the (2n+1)-round approximation with n cores (independent round keys).
#   LLBC-128-128, rotations (3, 19): exact distribution (product over groups, core_lib.py), binned to 0.01.
#   general rotations: per-core distribution from a sample of random keys (ring_tm.py), then convolution.
# Data model (Selcuk): N = 2^(w + DELTA), DELTA = log2((z_PS + z_a)^2) for advantage a bits and success probability PS = 0.9.
#   python3 -I scenario.py 128 <alpha hex> ...            python3 -I scenario.py gen <b1> <b2> <keys sampled> <alpha hex> ...
import sys, os, math, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from statistics import NormalDist
ND = NormalDist()
def delta(a, ps=0.9): return 2 * math.log2(ND.inv_cdf(ps) - ND.inv_cdf(2.0 ** (-a - 1)))
BIN = 100
def conv(d1, d2):
    out = collections.defaultdict(float)
    for w1, p1 in d1.items():
        for w2, p2 in d2.items(): out[w1 + w2] += p1 * p2
    return dict(out)
def power(d, n):
    r = {0: 1.0}
    for _ in range(n): r = conv(r, d)
    return r
def report(name, core, wavg, guess_bits_one, guess_bits_two, nmax):
    """core: dict binned weight -> probability (zero-correlation keys excluded; total mass = fraction of nonzero keys)"""
    f1 = sum(core.values())
    print(f'{name}: per core nonzero keys 2^{math.log2(f1):.2f}, key-averaged weight {wavg:.2f}, weights of nonzero keys {min(core) / BIN:.2f} .. {max(core) / BIN:.2f}')
    print('  n  rounds(dist/1-sided/2-sided) | key-averaged: ELP weight, data 1-sided, 2-sided | fixed key: nonzero keys, keys for which the key-averaged data suffices (1-sided), median weight of nonzero keys | weak-key classes: log2 fraction of keys with weight <= 60 / 80 / 100 / 120')
    for n in range(1, nmax + 1):
        d = power(core, n); elp = n * wavg; d1 = delta(guess_bits_one); d2 = delta(guess_bits_two)
        tot = sum(d.values()); items = sorted(d.items()); acc = 0; med = None
        for w, p in items:
            acc += p
            if med is None and acc >= tot / 2: med = w / BIN
        def frac(W): return sum(p for w, p in items if w / BIN <= W)
        lf = lambda x: f'{math.log2(x):.1f}' if x > 0 else 'none'
        print(f'  {n}  {2 * n + 1}/{2 * n + 2}/{2 * n + 3} | {elp:.1f}, 2^{elp + d1:.1f}, 2^{elp + d2:.1f} | 2^{lf(tot)}, 2^{lf(frac(elp))}, {med:.1f} | ' + ' / '.join(lf(frac(W)) for W in (60, 80, 100, 120)))
if sys.argv[1] == '128':
    import core_lib as cl
    for a in sys.argv[2:]:
        g = int(a, 16); core = {0: 1.0}; act = 0
        for (u, av, bv) in cl.groups(g):
            if not (av or bv): continue
            act += 1; dist = collections.defaultdict(float)
            for v in cl.C[0][av][bv]:
                if v: dist[round(-2 * math.log2(abs(v) / 16.0) * BIN)] += 1 / 16.0
            core = conv(core, dict(dist))
        _, fr, mean, best = cl.stats(g)
        report(f'LLBC-128-128 alpha {g:016x} ({act} groups)', core, mean, 4 * act, 8 * act, 5)
else:
    import ring_tm as tm
    b1, b2, NK = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = random.Random(77)
    def rol(x, k): return tm.roln(x, k, 64)
    def mixword(ML, MR):
        m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
        return m4 ^ m5
    def par(x): return bin(x).count('1') & 1
    for a in sys.argv[5:]:
        g = int(a, 16); vA = sum(par(g & mixword(1 << i, 0)) << i for i in range(64)); vB = sum(par(g & mixword(0, 1 << i)) << i for i in range(64))
        s2 = sum(1 for i in range(16) if vA >> 4 * i & 15); s1 = sum(1 for i in range(16) if vB >> 4 * i & 15); core = collections.defaultdict(float); m2 = 0.0
        for _ in range(NK):
            num, den = tm.corr(16, b1, b2, 0, vB, vA, rng.getrandbits(64))
            if num: c2 = (num / den) ** 2; m2 += c2 / NK; core[round(-math.log2(c2) * BIN)] += 1.0 / NK
        report(f'rotations ({b1}, {b2}) alpha {g:016x} (S2 cells {s2}, S1 cells {s1}; {NK} sampled keys)', dict(core), -math.log2(m2), 4 * s2, 4 * s2 + 4 * s1, 5)
