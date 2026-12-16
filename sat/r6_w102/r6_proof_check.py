# 6-round proof check (read-only): for each of the 176 queries, which results close it (provenance),
# and whether every split covers all cases. Lab records are only read.
# usage: python3 -I r6_proof_check.py <lab dir> <home snapshot> <out dir> [--extra <results file> <tag>]...
#   --extra: result lines kept outside the lab records (e.g. HPC Painless), merged after the lab files.
import collections, os, sys
L, home_snap, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
extra = [(sys.argv[i + 1], sys.argv[i + 2]) for i, a in enumerate(sys.argv) if a == '--extra']
TYPES = ['010110', '010111', '011011', '011101', '011110', '011111', '101011', '101101', '101111', '110111', '111111']
B1, WMAX = 12, 102          # one active round >= 12; the queries ask for weight <= 102
problems = []

# ---- results: last line for a name wins (same rule as merged_status / balancer)
R = {}
def load(path, src, tag=None):
    for l in open(path):
        f = l.split()
        if len(f) >= 2: R[f[0]] = (f[1], f[2] if len(f) > 2 else '', tag or (f[3] if len(f) > 3 else ''), src)
for p in ('pkg', 'pkg2', 'pkg3'):
    if os.path.exists(f'{L}/{p}/results.txt'): load(f'{L}/{p}/results.txt', f'{p}/results.txt')
for path, tag in extra: load(path, os.path.basename(path), tag)
home = {}
for l in open(home_snap):
    f = l.split()
    if len(f) >= 2: home[f[0]] = (f[1], f[2] if len(f) > 2 else '', 'home', os.path.basename(home_snap))

# ---- tree
pieces = collections.defaultdict(list); win = {}
for q in ('jobs', 'jobs2'):
    for l in open(f'{L}/{q}/pieces.tsv'):
        if l.strip():
            n, b, w = l.rstrip('\n').split('\t'); pieces[b].append(n); win[n] = w
kids = collections.defaultdict(list)
for t in ('coarse', 'tree2'):
    for l in open(f'{L}/jobs3/{t}.tsv'):
        if l.strip(): c, p = l.strip().split('\t'); kids[p].append(c)

def parse(name):   # windows in a piece name: [(a, b, lo, hi)]
    out = []
    for part in name.split('_w')[1:]:
        st, rng = part.split('_')[:2]; a, b = map(int, st.split('-')); lo, hi = map(int, rng.split('-'))
        out.append((a, b, lo, hi))
    return out

# ---- coverage of the first split (jobs, jobs2): bins of one window sum must cover lo..hi (even, no gap/overlap)
FIRST = {('011101', '2-4'): (48, 90), ('011110', '2-4'): (48, 90), ('011111', '2-4'): (48, 78), ('111111', '1-3'): (48, 54),
         ('011011', '2-3'): (36, 66), ('101101', '3-4'): (36, 78), ('101111', '4-6'): (48, 78)}
for b, ns in pieces.items():
    ws = [win[n] for n in ns]
    if ws == [''] or (len(ns) == 1 and ns[0] == b): continue          # not split
    t = b[1:7]; w0 = {w.split(':')[0] for w in ws}
    if len(w0) != 1 or (t, w0.copy().pop()) not in FIRST: problems.append(f'first split {b}: windows {ws}'); continue
    lo, hi = FIRST[(t, w0.pop())]
    cov = sorted(v for w in ws for v in range(int(w.split(':')[1]), int(w.split(':')[2]) + 1, 2))
    if cov != list(range(lo, hi + 1, 2)) or any(int(x) % 2 for w in ws for x in w.split(':')[1:]):
        problems.append(f'first split {b}: covers {cov[:3]}..{cov[-3:]} expected {lo}..{hi}')

# ---- coverage of the later splits (coarse.tsv, tree2.tsv)
for p, cs in kids.items():
    if len(cs) == 1 and cs[0] == 'red_' + p: continue   # equivalent reduced version (fold / edge), same question
    pw, t = parse(p), p[1:7]
    cw = [parse(c) for c in cs]
    if all(len(w) == len(pw) for w in cw):               # value split of the same window: a-b -> v-v
        a, b, lo, hi = pw[-1]
        vals = sorted(w[-1][2] for w in cw)
        ok = all(w[:-1] == pw[:-1] and w[-1][:2] == (a, b) and w[-1][2] == w[-1][3] for w in cw) and vals == list(range(lo, hi + 1, 2))
        if not ok: problems.append(f'value split {p}: {vals}')
    elif all(len(w) == len(pw) + 1 for w in cw):         # second window on one more round: u = lo2..hi2
        a2, b2 = cw[0][-1][:2]; inwin = set(range(pw[0][0], pw[0][1] + 1)) | set(range(a2, b2 + 1))
        active = [k + 1 for k, ch in enumerate(t) if ch == '1']
        v = pw[-1][2]
        others = [k for k in active if k not in inwin]
        lo2 = B1 * len([k for k in range(a2, b2 + 1) if k in active]); hi2 = WMAX - v - B1 * len(others)
        vals = sorted(w[-1][2] for w in cw)
        ok = pw[-1][2] == pw[-1][3] and all(w[:-1] == pw and w[-1][:2] == (a2, b2) and w[-1][2] == w[-1][3] for w in cw) \
            and all(k in active for k in range(a2, b2 + 1)) and vals == list(range(lo2, hi2 + 1, 2))
        if not ok: problems.append(f'second split {p}: {vals} expected {lo2}..{hi2}')
    else: problems.append(f'split {p}: mixed children')

# ---- closure with provenance
def closed(x, allow):
    r = R.get(x)
    if r and r[0] == 'UNSAT' and allow(r): return True
    return bool(kids.get(x)) and all(closed(c, allow) for c in kids[x])
def leaves(x, allow, path):
    r = R.get(x)
    if r and r[0] == 'UNSAT' and allow(r): return [(path + [x], r)]
    out = []
    for c in kids.get(x, []): out += leaves(c, allow, path + [x])
    return out
ALL = lambda r: True
LABK = lambda r: not r[2].startswith('hpc')            # lab Kissat and home results only
rows, nclosed, nlab = [], 0, 0
sat = sorted([n for n, r in R.items() if r[0] == 'SAT'] + [n for n, r in home.items() if r[0] == 'SAT'])
for t in TYPES:
    for j in range(16):
        b = f't{t}_j{j:02d}'
        if home.get(b, ('',))[0] == 'UNSAT':
            nclosed += 1; nlab += 1; rows.append((b, 'closed', 'home', b, *home[b])); continue
        if b not in pieces: rows.append((b, 'OPEN', 'no pieces', '', '', '', '', '')); continue
        ok = all(closed(n, ALL) for n in pieces[b]); oklab = all(closed(n, LABK) for n in pieces[b])
        nclosed += ok; nlab += oklab
        for n in pieces[b]:
            if closed(n, ALL):
                for pth, r in leaves(n, ALL, []): rows.append((b, 'closed', 'lab' if oklab else 'needs HPC', ' > '.join(pth), *r))
            else: rows.append((b, 'OPEN', '', n, '', '', '', ''))
os.makedirs(OUT, exist_ok=True)
with open(f'{OUT}/r6_provenance.tsv', 'w', encoding='utf8') as o:
    o.write('query\tstatus\tclosed with\tpiece path (query piece > ... > leaf)\tresult\tseconds\ttag\tsource\n')
    for r in rows: o.write('\t'.join(map(str, r)) + '\n')
tags = collections.Counter(r[6] for r in rows if r[1] == 'closed')
print(f'closed {nclosed} / 176 (without HPC results: {nlab} / 176), SAT results: {len(sat)} {sat}')
print('leaf results by tag: ' + ', '.join(f'{k or "-"} {v}' for k, v in sorted(tags.items())))
nfirst = sum(1 for b, ns in pieces.items() if not (len(ns) == 1 and ns[0] == b))
nred = sum(1 for p, cs in kids.items() if len(cs) == 1 and cs[0] == 'red_' + p)
print(f'splits checked: first {nfirst}, later {len(kids) - nred} (+ {nred} reduced-version links)')
print(f'coverage problems: {len(problems)}'); [print('  ', p) for p in problems]
print('queries needing HPC results: ' + ' '.join(sorted({r[0] for r in rows if r[2] == 'needs HPC'})))
print('open: ' + ' '.join(sorted({r[0] for r in rows if r[1] == 'OPEN'})))
