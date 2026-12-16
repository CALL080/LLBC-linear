# Fixed-key correlation of the one-round core alpha.F_K(L) (zero input mask), figure order.
# rotl3 and rotl19 cut L on the same nibble grid (19 - 3 = 16), so the correlation is an exact product over 16 groups,
# each depending on 4 bits of L and 4 bits of K_hi.
import math, sys, collections, random, itertools
sys.argv = [sys.argv[0]] + sys.argv[1:]
exec(open(sys.argv[1], encoding='utf-8-sig').read().split("for a in [int")[0])   # reuse definitions of core_hull.py
alpha = int(sys.argv[2], 16)
vA, vB, act, best, hull, ntr = core(alpha)
tabs = []
for m in range(16):
    a, b = nib(vA, m), nib(vB, (m - 4) % 16)
    row = [sum(1 - 2 * (par(a & S2[x ^ k]) ^ par(b & S1[x])) for x in range(16)) / 16.0 for k in range(16)]
    tabs.append(row)
    if a or b:
        cnt = collections.Counter(abs(v) for v in row)
        print(f'group {m:2d}: S2 mask {a:x}, S1 mask {b:x}  |corr| over the 16 key nibbles: ' + ', '.join(f'{v:g} x{n}' for v, n in sorted(cnt.items())))
# exact distribution of the product over keys
dist = collections.Counter({1.0: 1})
for row in tabs:
    nd = collections.Counter()
    for v, n in dist.items():
        for c, k in collections.Counter(abs(x) for x in row).items(): nd[v * c] += n * k
    dist = nd
tot = 16 ** 16
print('mean of corr^2 over keys: 2^%.3f' % math.log2(sum(v * v * n for v, n in dist.items()) / tot), '(hull formula: 2^%.3f)' % math.log2(hull))
print('fraction of keys with corr = 0: %.6f' % (dist.get(0.0, 0) / tot))
acc = 0
for v, n in sorted(dist.items(), reverse=True):
    if v == 0: continue
    acc += n; print('  corr^2 = 2^%.2f : fraction %.6f (cumulative %.6f)' % (2 * math.log2(v), n / tot, acc / tot))
# Monte Carlo check of the product formula on the real 64-bit round function for one random key (one nonzero-heavy group structure)
def F(L, K):
    a = rol(L ^ K, 19); b = rol(L, 3)
    A = sum(S2[nib(a, j)] << (4 * j) for j in range(16)); B = sum(S1[nib(b, j)] << (4 * j) for j in range(16))
    return mixword(A, B)
random.seed(1); N = 1 << 16
for t in range(3):
    K = random.getrandbits(64)
    # exact product from the tables: group m uses L,K bits of nibble position (m-4... ) -> compute by direct evaluation on a structured sample instead
    # exact value by enumerating only the active groups is not needed: compare sign-free magnitude by full enumeration of active bits
    actbits = 0
    for m in range(16):
        if nib(vA, m): actbits |= rol(0xF << (4 * m) & M64, 64 - 19)
        if nib(vB, m): actbits |= rol(0xF << (4 * m) & M64, 64 - 3)
    nb = bin(actbits).count('1')
    s = 0
    for i in range(N):
        s += 1 - 2 * par(alpha & F(random.getrandbits(64), K))
    print(f'key {K:016x}: sampled corr = {s / N:+.4f} (2^16 samples, noise ~ 0.004), active L bits = {nb}')

