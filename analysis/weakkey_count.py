# Heuristic count of weak keys: for n active rounds (independent uniform round keys), the probability that one mask of the list
# has total core weight (-log2 of the product of corr^2) <= T, summed over the masks (union bound / expected number of masks).
#   python3 -I weakkey_count.py <cores tsv> <max best-key weight of a mask> <out tsv>
import sys, os, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
cores, maxbest, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
STEP = 0.01; TMAX = 130.0; NB = int(TMAX / STEP) + 1
rows = [l.split('\t') for l in open(cores).read().splitlines()[1:]]
sel = [int(r[0], 16) for r in rows if float(r[5]) <= maxbest]
print('masks (classes) with best-key weight <=', maxbest, ':', len(sel), flush=True)
def round_dist(g):
    d = np.zeros(NB); d[0] = 1.0
    for (_, a, b) in cl.groups(g):
        if not (a or b): continue
        e = np.zeros(700)
        for v in cl.C[0][a][b]:
            if v: e[int(round(-2 * math.log2(abs(v) / 16.0) / STEP))] += 1 / 16.0
        d = np.convolve(d, e)[:NB]
    return d
NS = range(1, 11); TS = (40, 60, 80, 100, 110, 120, 124)
def one(g):
    d1 = np.trim_zeros(round_dist(g), 'b'); d = np.zeros(NB); d[0] = 1.0; r = {}
    for n in NS:
        d = np.convolve(d, d1)[:NB]
        cum = np.cumsum(d)
        for T in TS: r[(n, T)] = float(cum[int(T / STEP)])
    return g, r
tot = {(n, T): 0.0 for n in NS for T in TS}; bestm = {(n, T): (0.0, 0) for n in NS for T in TS}
import multiprocessing as mp
with mp.Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 1) as pool:
    for i, (g, r) in enumerate(pool.imap_unordered(one, sel, chunksize=4)):
        for key, p in r.items():
            tot[key] += 16 * p
            if p > bestm[key][0]: bestm[key] = (p, g)
        if i % 100 == 0: print(i, flush=True)
lg = lambda x: '%.1f' % math.log2(x) if x > 0 else '-inf'
with open(out, 'w', newline='\n') as o:
    o.write('active rounds n\tT (total weight <= T)\tlog2 expected masks per key (all selected masks, 16 rotations)\tlog2 weak keys of 2^128 (heuristic)\tbest single mask\tlog2 key fraction of that mask\n')
    for n in NS:
        for T in TS:
            p, g = bestm[(n, T)]
            o.write(f'{n}\t{T}\t{lg(tot[(n, T)])}\t{lg(tot[(n, T)] * 2.0 ** 128) if tot[(n, T)] < 1 else "128 (all)"}\t{g:016x}\t{lg(p)}\n')
print(open(out).read())
