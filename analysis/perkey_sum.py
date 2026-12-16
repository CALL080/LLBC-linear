# Summary of perkey_mc output: per (model, n): keys, fraction with a nonzero mask, quantiles of the best weight (over keys with a nonzero mask),
# fractions of all keys with best weight <= 40 / 60 / 80 / 100 / 120, mean number of nonzero masks.
#   python3 -I perkey_sum.py <tsv> ...
import sys, collections
for path in sys.argv[1:]:
    rows = collections.defaultdict(list)
    for l in open(path).read().splitlines()[1:]:
        f = l.split('\t'); rows[(f[0], int(f[1]))].append((int(f[3]), float(f[4])))
    print(path)
    for (model, n), v in sorted(rows.items()):
        nz = sorted(w for c, w in v if c); N = len(v)
        q = lambda p: '%.1f' % nz[min(len(nz) - 1, int(p * len(nz)))] if nz else '-'
        fr = ' '.join('<=%d: %.4f' % (T, sum(1 for w in nz if w <= T) / N) for T in (40, 60, 80, 100, 120))
        print(f'  {model} n={n}: keys {N}, with a nonzero mask {len(nz) / N:.4f}, best weight min/5%/50%/95% {q(0)}/{q(0.05)}/{q(0.5)}/{q(0.95)}, '
              f'fraction of keys with best weight {fr}, nonzero masks per key (mean) {sum(c for c, w in v) / N:.3g}')
