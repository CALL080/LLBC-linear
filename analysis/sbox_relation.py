# Relation between S1 and S2: all (a, b, k) with a.S2(x ^ k) ^ b.S1(x) constant in x (correlation +-1),
# and the distribution of |16*corr| over all (a, b, k) with a, b != 0.
#   python3 -I sbox_relation.py
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
hist = collections.Counter(); full = collections.defaultdict(list)
for a in range(1, 16):
    for b in range(1, 16):
        for k in range(16):
            v = cl.C[0][a][b][k]; hist[abs(v)] += 1
            if abs(v) == 16: full[(a, b)].append(k)
print('distribution of |16*corr| over 15*15*16 = 3600 (a, b, k):', dict(sorted(hist.items())))
print('pairs (a, b) with a constant sum for some key nibble:', len(full))
for (a, b), ks in sorted(full.items()): print(f'  a={a:x} b={b:x} keys {" ".join(f"{k:x}" for k in ks)}')
# per pair: number of nonzero keys and the largest |16*corr|
pairs = collections.Counter()
for a in range(1, 16):
    for b in range(1, 16):
        row = [abs(v) for v in cl.C[0][a][b]]; pairs[(sum(1 for v in row if v), max(row))] += 1
print('pairs by (nonzero keys, max |16*corr|):', dict(sorted(pairs.items())))
