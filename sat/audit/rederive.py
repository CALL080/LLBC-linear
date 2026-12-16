# Re-derive the lower-bound values used as implications, with the independent model (indmodel.py).
#   python3 -I rederive.py <design.json> <kissat> <workdir> [targets...]
# target syntax: B<R> (all trails of R rounds) or a type string like 0110; value taken from the table below.
# For each target: W = value - 2 must be UNSAT; for values claimed exact ("eq"), W = value must be SAT and the
# solution is decoded and re-checked by gen_trail.check (independent weight recomputation).
import os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_trail as G, indmodel as M

TABLE = {   # value, kind  (B_r and typelb.KNOWN / r6lb.py known; "eq" where the project states the exact minimum)
    'B2': (12, 'eq'), 'B3': (24, 'eq'), 'B4': (52, 'eq'), 'B5': (72, 'eq'),
    '1': (12, 'ge'), '11': (24, 'ge'), '10': (12, 'ge'), '01': (12, 'ge'),
    '010': (36, 'eq'), '011': (36, 'ge'), '110': (36, 'ge'), '111': (48, 'eq'), '101': (24, 'ge'),
    '1010': (54, 'ge'), '0101': (54, 'ge'), '1111': (52, 'ge'), '0110': (52, 'ge'),
    '01110': (72, 'eq'), '01010': (72, 'eq'),
}
design, kissat, work = sys.argv[1:4]
targets = sys.argv[4:] or list(TABLE)
os.makedirs(work, exist_ok=True)
env = M.env_ind(design)
M.selftest(env)

def run(f, name):
    p = f'{work}/{name}.cnf'; open(p, 'w').write(f.dimacs())
    t0 = time.time(); r = subprocess.run([kissat, '-q', p], capture_output=True, text=True); dt = time.time() - t0
    os.remove(p)
    val = {}
    for l in r.stdout.splitlines():
        if l.startswith('v '):
            for x in l[2:].split():
                x = int(x)
                if x: val[abs(x)] = x > 0
    return {10: 'SAT', 20: 'UNSAT'}.get(r.returncode, f'rc{r.returncode}'), dt, val

def decode(R, vs, val):
    bits = lambda ids: sum(1 << b for b, v in enumerate(ids) if val.get(v))
    t = dict(R=R, g={k: bits(vs['g'][k]) for k in range(R + 2)}, rounds=[])
    for k in range(1, R + 1):
        r = {n: bits(vs['V'][k][n]) for n in ('uA', 'vA', 'uB', 'vB')}
        r['w'] = sum(env['W'][n, G.nib(u, i), G.nib(v, i)] for n, u, v in (('SA', r['uA'], r['vA']), ('SB', r['uB'], r['vB'])) for i in range(16))
        r['act'] = 0; t['rounds'].append(r)
    t['total'] = sum(r['w'] for r in t['rounds'])
    G.check(env, t); return t

# sanity of the whole independent model: pinned random genuine trails
import random
rnd = random.Random(7); bad = 0
for R in (1, 2, 3, 4, 5):
    t = None
    while t is None: t = G.random_trail(env, R, rnd, rnd.choice([1, 2, 4, 16]))
    for W, exp in ((t['total'], 'SAT'), (t['total'] - 2, 'UNSAT')):
        f, _ = M.build(env, R, W, fix=t); got = run(f, f'pin{R}_{W}')[0]
        bad += got != exp; print(f'pinned random trail R={R} weight {t["total"]}: W={W} {got}' + ('' if got == exp else f' <-- expected {exp}'), flush=True)
assert not bad, 'independent model rejects a genuine trail or miscounts weight'

# Matsui windows may use only values re-derived by THIS model in this or an earlier run (given with --B r=v,...)
Bind = {}
if targets and targets[0].startswith('--B='):
    Bind = {int(x.split('=')[0]): int(x.split('=')[1]) for x in targets[0][4:].split(',')}; targets = targets[1:]
    print(f'Matsui windows with independently re-derived B: {Bind}', flush=True)
    for R in (3, 4, 5):          # the windows must not exclude genuine trails
        t = None
        while t is None: t = G.random_trail(env, R, rnd, 2)
        f, _ = M.build(env, R, t['total'], fix=t, B=Bind); got = run(f, f'pinB{R}')[0]
        print(f'pinned random trail R={R} with windows: W={t["total"]} {got}', flush=True); assert got == 'SAT'

for tg in targets:
    v, kind = TABLE[tg]
    R, typ = (int(tg[1:]), None) if tg.startswith('B') else (len(tg), tg)
    f, _ = M.build(env, R, v - 2, typ, B=Bind); res, dt, _ = run(f, f'{tg}_lo')
    line = f'{tg:6s} claimed {"=" if kind == "eq" else ">="}{v}: W={v - 2} {res} ({dt:.1f}s)'
    ok = res == 'UNSAT'
    if kind == 'eq':
        f, vs = M.build(env, R, v, typ, B=Bind); res2, dt2, val = run(f, f'{tg}_hi')
        line += f'; W={v} {res2} ({dt2:.1f}s)'
        if res2 == 'SAT':
            t = decode(R, vs, val); line += f' -> witness weight {t["total"]} rw={[r["w"] for r in t["rounds"]]} (re-checked)'
        ok = ok and res2 == 'SAT'
    print(line + ('' if ok else '   <-- MISMATCH'), flush=True)
