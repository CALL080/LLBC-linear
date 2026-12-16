# Enumerate all F-output masks g ("cores": zero input mask) with at most G active groups, and rank them by
# the fraction of round keys with nonzero correlation and by the key-averaged weight.
#   python -I alpha_search.py <G> <out tsv>
# A group is usable only if both its S2 mask a and its S1 mask b are nonzero (one alone is balanced -> correlation 0 for every key).
import sys, os, math, itertools, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
G = int(sys.argv[1]); out = sys.argv[2]
C0 = cl.C[0]
Z = [[sum(1 for v in C0[a][b] if v) for b in range(16)] for a in range(16)]            # keys (of 16) with nonzero correlation
MEAN = [[sum(v * v for v in C0[a][b]) / (16 * 256.0) for b in range(16)] for a in range(16)]
BEST = [[max(v * v for v in C0[a][b]) / 256.0 for b in range(16)] for a in range(16)]
pairs = [(a, b) for a in range(1, 16) for b in range(1, 16)]
print('pairs (a, b != 0): %d, with some nonzero key: %d' % (len(pairs), sum(1 for a, b in pairs if Z[a][b])))
print('nonzero keys per usable pair:', sorted(collections.Counter(Z[a][b] for a, b in pairs if Z[a][b]).items()))
wmin = min(-math.log2(MEAN[a][b]) for a, b in pairs if Z[a][b])
print('smallest key-averaged weight of one group: %.3f, smallest best-key weight: %.3f' % (wmin, min(-math.log2(BEST[a][b]) for a, b in pairs if Z[a][b])))
print('largest key fraction of one group: %d/16' % max(Z[a][b] for a, b in pairs))

# span of g kept as (g, vA | vB << 64)
img = lambda g: (lambda v: v[0] | (v[1] << 64))(cl.mwT(g))
def tag(v, m): return ((v >> (4 * m)) & 15) | (((v >> (64 + 4 * ((m - 4) % 16))) & 15) << 4)
def restrict(basis, m):
    """sub-span on which group m is inactive"""
    piv = {}; ker = []
    for g, v in basis:
        t = tag(v, m)
        while t:
            h = t.bit_length() - 1
            if h not in piv: piv[h] = (t, g, v); break
            pt, pg, pv = piv[h]; t ^= pt; g ^= pg; v ^= pv
        else: ker.append((g, v))
    return ker
found = {}
def canon(g): return min(cl.rol(g, 4 * j) for j in range(16))
def leaf(basis):
    d = len(basis); g = 0; v = 0
    for i in range(1, 1 << d):
        j = (i & -i).bit_length() - 1; g ^= basis[j][0]; v ^= basis[j][1]     # Gray code
        z = 1; ok = True; act = 0
        for m in range(16):
            a = (v >> (4 * m)) & 15; b = (v >> (64 + 4 * ((m - 4) % 16))) & 15
            if a or b:
                zz = Z[a][b] if (a and b) else 0
                if not zz: ok = False; break
                z *= zz; act += 1
        if ok:
            c = canon(g)
            if c not in found: found[c] = (act, z)
nleaf = 0
def dfs(m, basis, nact):
    global nleaf
    if not basis: return
    if m == 16: nleaf += 1; leaf(basis); return
    dfs(m + 1, restrict(basis, m), nact)
    if nact < G: dfs(m + 1, basis, nact + 1)
# rotation symmetry: group 0 active without loss of generality is not used here (all supports are visited; results are deduplicated)
dfs(0, [(1 << i, img(1 << i)) for i in range(64)], 0)
print('supports visited with a nonzero solution space: %d, cores found (up to nibble rotation): %d' % (nleaf, len(found)))
rows = []
for g, (act, z) in found.items():
    a_, frac, mean, best = cl.stats(g)
    single = sum(-math.log2(max(cl.C[u][a][0][0] ** 2 for u in range(16)) / 256.0) for (_, a, b) in cl.groups(g) if a) + \
             sum(-math.log2(max(sum(1 - 2 * (cl.PAR[u & x] ^ cl.PAR[b & cl.S1[x]]) for x in range(16)) ** 2 for u in range(16)) / 256.0) for (_, a, b) in cl.groups(g) if b)
    rows.append((g, act, frac, mean, best, single))
rows.sort(key=lambda r: (r[3], -r[2]))
with open(out, 'w', newline='\n') as o:
    o.write('alpha\tactive groups\tkey fraction\t-log2 key fraction\tkey-averaged weight\tbest-key weight\tbest single fine trail (independent S-box layers, lower bound)\n')
    for g, act, frac, mean, best, single in rows:
        o.write(f'{g:016x}\t{act}\t{frac:.6g}\t{-math.log2(frac):.3f}\t{mean:.3f}\t{best:.3f}\t{single:.1f}\n')
print('by active groups:', sorted(collections.Counter(r[1] for r in rows).items()))
print('top by key-averaged weight:'); [print('  %016x act %d frac 2^-%.2f mean %.3f best %.3f' % (r[0], r[1], -math.log2(r[2]), r[3], r[4])) for r in rows[:8]]
rows.sort(key=lambda r: (-r[2], r[3]))
print('top by key fraction:'); [print('  %016x act %d frac 2^-%.2f mean %.3f best %.3f' % (r[0], r[1], -math.log2(r[2]), r[3], r[4])) for r in rows[:8]]
rows.sort(key=lambda r: (r[4], -r[2]))
print('top by best-key weight:'); [print('  %016x act %d frac 2^-%.2f mean %.3f best %.3f' % (r[0], r[1], -math.log2(r[2]), r[3], r[4])) for r in rows[:8]]
