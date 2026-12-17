#!/usr/bin/env python3
"""Checks the tables of measurements of the paper against the raw outputs of the C programs.

    python3 -I check_tables.py <directory with results_*.tsv and jobs_*_pred.tsv>

Raw formats. Correlation runs (llbc_fast lin): tag, rounds, log2 N, seed, mask, counter, measured correlation, seconds.
Key-recovery runs (llbc_kr): tag, rounds, log2 N, mask, true index, statistic of the true key, number of guesses with a larger
statistic, size of the tie class, next statistic, best guesses, seconds.
Random-key runs (llbc_kr2, e18*): tag, rounds, log2 N, guessed bits, true index, rank, statistic of the true key, best index,
best statistic, |best|, seconds.  Files *_pred.tsv hold the predictions written before the runs.
Python 3.8+, standard library only.
"""
import math, os, sys
D = sys.argv[1]; RES = []
def rows(name): return [l.rstrip('\n').split('\t') for l in open(os.path.join(D, name)) if l.strip() and l[0] != '#']
def pred(name):
    r = rows(name); h = r[0]; return {x[0]: dict(zip(h, x)) for x in r[1:]}
def check(where, text, ok, value=''):
    RES.append(ok); print(f"[{'PASS' if ok else 'FAIL'}] {where}: {text}" + (f'   [{value}]' if value != '' else ''), flush=True)
def sig(x, n): return float(f'{x:.{n - 1}e}')
def med(v): v = sorted(v); return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2

# ---------------------------------------------------------------- Table "corr" (Section V-C)
s1 = {r[0]: r for r in rows('results_s1.tsv')}; p1 = pred('jobs_s1_pred.tsv')
exp = {'s1_r3': (30, -5.2734e-2, -5.2714e-2), 's1_r5': (32, 2.7809e-3, 2.7860e-3), 's1_r7': (34, -1.4665e-4, -1.508e-4), 's1_r9': (40, -7.733e-6, -8.209e-6)}
ok = all(float(s1[t][2]) == n and sig(float(p1[t]['predicted corr']), len(f'{abs(p):.10e}'.split('e')[0].rstrip('0')) - 1) == p and sig(float(s1[t][6]), len(f'{abs(m):.10e}'.split('e')[0].rstrip('0')) - 1) == m
         for t, (n, p, m) in exp.items())
check('Table "corr"', 'N, predicted and measured correlation for 3, 5, 7, 9 rounds', ok, ', '.join(f'{s1[t][6]} (pred. {p1[t]["predicted corr"]})' for t in exp))
z = s1['s1_r7_zero']; check('Sec. V-C', 'one core key with predicted correlation zero: measured 2.2e-6 with noise 3.8e-6 (N = 2^36)', sig(abs(float(z[6])), 2) == 2.2e-6 and float(z[2]) == 36 and sig(2 ** -18, 2) == 3.8e-6, z[6])
e7 = rows('results_e7.tsv'); p7 = pred('jobs_e7_pred.tsv')
for R, cnt, mean, sd, noise in ((5, 20, 0.9996, 0.0017, 0.0014), (7, 10, 0.990, 0.031, 0.026)):
    rr = [float(r[6]) / float(p7[r[0]]['predicted corr (product of the cores, with sign)']) for r in e7 if int(r[1]) == R]
    m = sum(rr) / len(rr); s = math.sqrt(sum((x - m) ** 2 for x in rr) / (len(rr) - 1)); pr = abs(float(p7[[r[0] for r in e7 if int(r[1]) == R][0]]['predicted corr (product of the cores, with sign)']))
    check('Sec. V-C', f'{R} rounds, {cnt} key sets, 2^36 texts: measured / predicted has mean {mean} and standard deviation {sd} (noise alone {noise}); signs agree',
          len(rr) == cnt and abs(m - mean) < 0.0006 and abs(s - sd) < 0.0006 and abs(2 ** -18 / pr - noise) < 0.0006 and all(x > 0 for x in rr) and all(float(r[2]) == 36 for r in e7),
          f'{len(rr)} runs, mean {m:.4f}, sd {s:.4f}, noise {2 ** -18 / pr:.4f}')

# ---------------------------------------------------------------- Section VI: three rounds of LLBC-128-256, E16
g = rows('results_g519r.tsv') + rows('results_g519.tsv'); pg = {**pred('jobs_g519r_pred.tsv'), **pred('jobs_g519a_pred.tsv'), **pred('jobs_g519b_pred.tsv')}
dev = [abs(float(r[6]) - float(pg[r[0]]['predicted corr (product of the cores, with sign)'])) * 2 ** (float(r[2]) / 2) for r in g]
check('Sec. VI', '57 random keys, 3 rounds, 2^36 texts (54 with alpha_1, 3 with 0000810214221204): every measurement within 2.4 N^-1/2 of the prediction',
      len(g) == 57 and all(float(r[2]) == 36 for r in g) and max(dev) < 2.4 and sorted(r[4] for r in g) == ['0000810214221204'] * 3 + ['012cc5808eb23da6'] * 54, f'largest deviation {max(dev):.2f} sigma')
e = rows('results_e16.tsv'); pe = pred('jobs_e16_pred.tsv'); PC = 'predicted corr (product of the cores, with sign)'
dv = [(float(r[6]) - float(pe[r[0]][PC])) * 2 ** 23 for r in e]; rat = [float(r[6]) / float(pe[r[0]][PC]) for r in e]; pa = abs(float(pe[e[0][0]][PC]))
check('Sec. VI', 'five rounds (two cores of the best class), four runs of 2^46 texts, predicted +-3.187e-7 = 2.67 N^-1/2: measured -3.207, +4.711, -1.715, +3.814 (e-7); signs as predicted, every run within 1.3 N^-1/2',
      len(e) == 4 and all(float(r[2]) == 46 and r[4] == '012cc5808eb23da6' for r in e) and all(sig(abs(float(pe[r[0]][PC])), 4) == 3.187e-7 for r in e) and sig(pa * 2 ** 23, 3) == 2.67
      and [sig(float(r[6]), 4) for r in e] == [-3.207e-7, 4.711e-7, -1.715e-7, 3.814e-7] and all(q > 0 for q in rat) and max(abs(x) for x in dv) < 1.3,
      '; '.join(f'{r[6]} (ratio {q:.3f}, {x:+.2f} sigma)' for r, q, x in zip(e, rat, dv)))
m = sum(rat) / len(rat); nz = 2 ** -23 / pa / math.sqrt(len(rat))
check('Sec. VI', 'five rounds: measured / predicted has mean 1.05 over the four runs (noise alone 0.19)', sig(m, 3) == 1.05 and sig(nz, 2) == 0.19, f'{m:.4f} +- {nz:.4f}')

# ---------------------------------------------------------------- Table "krexp" (Section VII-E)
def kr(name): return {r[0]: r for r in rows(name)}
k1 = kr('results_kr1.tsv'); k2 = kr('results_kr2.tsv'); k3 = kr('results_kr3hi.tsv'); pk = {**pred('jobs_kr1_pred.tsv'), **pred('jobs_kr2_pred.tsv'), **pred('jobs_kr3hi_pred.tsv')}
TAB = [(4, 22, 5.273e-2, (5.271e-2, 5.215e-2), k1, 'kr1_r4'), (6, 26, 2.781e-3, (2.771e-3, 2.801e-3), k1, 'kr1_r6'), (8, 34, 1.466e-4, (1.449e-4, 1.554e-4), k1, 'kr1_r8'),
       (10, 40, 7.733e-6, (7.139e-6, 9.587e-6), k2, 'kr2_r10'), (8, 36, 6.518e-5, (6.339e-5, 5.923e-5), k3, 'kr3hi_r8')]
worst = 0.0
for R, lgN, p, st, f, tag in TAB:
    a, b = f[tag + 'A'], f[tag + 'B']; got = (abs(float(a[5])), abs(float(b[5]))); pp = float(pk[tag + 'A']['predicted |corr|'])
    worst = max(worst, max(abs(x / pp - 1) for x in got)) if tag != 'kr3hi_r8' else worst
    check('Table "krexp"', f'{R} rounds, 2^{lgN} texts: predicted {p:.3e}, statistics {st[0]:.3e} and {st[1]:.3e}, rank 1 and 1 without ties, true index as predicted',
          round(float(a[2])) == lgN and sig(pp, 4) == p and (sig(got[0], 4), sig(got[1], 4)) == st and all(x[6] == '0' and x[7] == '1' and x[4] == pk[x[0]]['true idx'] for x in (a, b)), f'{a[5]}, {b[5]}')
    check('Sec. VII-E', f'{R} rounds: the second-ranked guesses differ from the correct one in a single key cell',
          all(sum(c1 != c2 for c1, c2 in zip(x[4], x[9].split()[1].split(':')[0])) == 1 for x in (a, b)), f'{a[9].split()[1].split(":")[0]} vs {a[4]}, {b[9].split()[1].split(":")[0]} vs {b[4]}')
check('Sec. VII-E', 'rows 1-4: the statistic of the correct key is within 24% of the prediction', 0.235 < worst < 0.245, f'largest relative deviation {100 * worst:.1f}%')
k5 = rows('results_kr5.tsv')[0]
check('Sec. VII-E', 'two-sided attack on five rounds: 28-bit value, rank 1 without ties', len(k5[5]) == 7 and k5[7] == '0' and k5[8] == '1' and int(k5[1]) == 5, f'index {k5[5]}, statistic {k5[6]}')

# ---------------------------------------------------------------- Table "rand" (Sections VII-F, VII-G)
e13 = rows('results_e13.tsv'); p13 = pred('jobs_e13_pred.tsv'); W = {t: p13[t]['weight of corr^2'] for t in p13}
rk = {r[0]: int(r[6]) + 1 for r in e13}; first = [t for t in rk if rk[t] == 1]; low = [t for t in rk if W[t] != 'inf' and float(W[t]) <= 28.83 + 1e-9]
w30 = [t for t in rk if W[t] != 'inf' and abs(float(W[t]) - 30.0) < 0.01]; zero = [t for t in rk if W[t] == 'inf']
check('Table "rand", row 1', '128 random keys, 2^33 texts, mask 18c67bdec3d31bb9: rank 1 for 8 keys, exactly the 8 keys with fixed-key weight <= 28.83',
      len(e13) == 128 and all(float(r[2]) == 33 and r[3] == '18c67bdec3d31bb9' for r in e13) and len(first) == 8 and sorted(first) == sorted(low), f'{len(first)} keys, weights {sorted(set(W[t] for t in first))}')
check('Table "rand", row 1', 'three keys with weight 30.0 have ranks between 4,951 and 6,474; 117 keys have correlation zero, median rank 30,799 of 2^16',
      len(w30) == 3 and (min(rk[t] for t in w30), max(rk[t] for t in w30)) == (4951, 6474) and len(zero) == 117 and med([rk[t] for t in zero]) == 30799 and len(first) + len(w30) + len(zero) == 128,
      f'{sorted(rk[t] for t in w30)}, {len(zero)} keys, median {med([rk[t] for t in zero])}')
def e18(name, pname, lgN, mask_keys):
    r = rows(name); p = pred(pname); return r, p, {x[0]: int(x[5]) for x in r}, {t: p[t]['weight'] for t in p}, {t: float(p[t]['signal/noise']) for t in p}
r, p, rk, W, SN = e18('results_e18a.tsv', 'jobs_e18a_pred.tsv', 34, 128); first = [t for t in rk if rk[t] == 1]; hi = [t for t in rk if SN[t] >= 6]; zero = [t for t in rk if W[t] == 'inf']
check('Table "rand", row 2', '128 random keys, 2^34 texts, alpha_1: rank 1 for 26 keys; signal-to-noise >= 6: 21 of 23; correlation zero: 0 of 59',
      len(r) == 128 and all(float(x[2]) == 34 for x in r) and len(first) == 26 and len(hi) == 23 and sum(rk[t] == 1 for t in hi) == 21 and len(zero) == 59 and not any(rk[t] == 1 for t in zero),
      f'{len(first)} keys; {sum(rk[t] == 1 for t in hi)} of {len(hi)}; {sum(rk[t] == 1 for t in zero)} of {len(zero)}')
r, p, rk, W, SN = e18('results_e18b.tsv', 'jobs_e18b_pred.tsv', 38, 64); cls = lambda w: [t for t in rk if W[t] == w]
check('Table "rand", row 3', '64 random keys, 2^38 texts, alpha_2: rank 1 for 14 keys; weight 29.66: 2 of 2; 32.83: 12 of 14; 36.00: 0 of 48',
      len(r) == 64 and all(float(x[2]) == 38 for x in r) and sum(v == 1 for v in rk.values()) == 14 and [(len(cls(w)), sum(rk[t] == 1 for t in cls(w))) for w in ('29.66', '32.83', '36.00')] == [(2, 2), (14, 12), (48, 0)],
      [(w, sum(rk[t] == 1 for t in cls(w)), len(cls(w))) for w in ('29.66', '32.83', '36.00')])
r, p, rk, W, SN = e18('results_e18c.tsv', 'jobs_e18c_pred.tsv', 42, 8); cls = lambda w: [t for t in rk if W[t] == w]
ratio = [abs(float(x[6])) / float(p[x[0]]['exact |corr| of the approximation']) for x in r]
check('Table "rand", row 4', '8 random keys, 2^42 texts, alpha_2: rank 1 for all 8; weight 36.00: 6, 32.83: 1, 29.66: 1; signal-to-noise at least 8',
      len(r) == 8 and all(float(x[2]) == 42 for x in r) and all(v == 1 for v in rk.values()) and [len(cls(w)) for w in ('36.00', '32.83', '29.66')] == [6, 1, 1] and min(SN.values()) >= 8,
      'statistic / prediction: ' + ', '.join(f'{x:.2f}' for x in ratio))

# ---------------------------------------------------------------- Appendix A (the other order of the MixWord inputs)
c1 = {r[0]: r for r in rows('results_c1.tsv')}; pc = pred('jobs_c1_pred.tsv')
print('       Appendix A, measured (predicted): ' + ', '.join(f'{t}: {c1[t][6]} ({pc[t]["predicted corr"]})' for t in ('c1_r3', 'c1_r5', 'c1_r7', 'c1_r9') if t in c1 and t in pc))
kc = kr('results_krc.tsv')
print('       Appendix A, key recovery: ' + ', '.join(f'{t}: statistic {kc[t][5]}, {kc[t][6]} larger, tie class {kc[t][7]}' for t in sorted(kc)))

print(f'\n{len(RES)} checks, {RES.count(False)} failed')
sys.exit(1 if False in RES else 0)
