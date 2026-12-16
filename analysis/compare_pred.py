# Compare measured correlations (llbc_lin output) with predictions.
#   python3 -I compare_pred.py <results tsv> <pred tsv>
# Per job: measured, predicted, ratio, deviation in units of the sampling noise 2^(-log2N/2). Per round count: summary of the ratios.
import sys, math, collections
res = {}
for l in open(sys.argv[1]).read().splitlines():
    f = l.split('\t')
    if len(f) >= 7: res[f[0]] = (int(f[1]), float(f[2]), float(f[6]))
by = collections.defaultdict(list)
for l in open(sys.argv[2]).read().splitlines()[1:]:
    f = l.split('\t')
    if f[0] not in res: print(f[0], 'missing'); continue
    R, lg, c = res[f[0]]; p = float(f[3]); noise = 2 ** (-lg / 2)
    by[R].append((f[0], c, p, c / p, (c - p) / noise))
for R, v in sorted(by.items()):
    for tag, c, p, ratio, z in v: print(f'{tag}\tmeasured {c:+.6e}\tpredicted {p:+.6e}\tratio {ratio:.4f}\tz {z:+.2f}')
    r = [x[3] for x in v]; z = [x[4] for x in v]; n = len(v); m = sum(r) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in r) / (n - 1)) if n > 1 else 0
    print(f'R={R}: jobs {n}, ratio mean {m:.4f}, sd {sd:.4f}, min {min(r):.4f}, max {max(r):.4f}; sign agreement {sum(1 for x in r if x > 0)}/{n}; '
          f'z: rms {math.sqrt(sum(x * x for x in z) / n):.2f}, max |z| {max(abs(x) for x in z):.2f}, |z| > 2: {sum(1 for x in z if abs(x) > 2)}, |z| > 3: {sum(1 for x in z if abs(x) > 3)}')
