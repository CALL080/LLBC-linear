# Completeness test of the search pipeline (gen78.py -> cvcmod -> cvc2cnf.py -> Kissat) against random genuine trails
# made by gen_trail.py (independent of the project code). Run inside a throwaway container:
#   python3 -I completeness_test.py <design.json> <project dir> <kissat> <workdir> <trails per R> [seed] [lab cvc2cnf.py]
# For each trail (type all-active, after the reversal / rotation normalisation the case split relies on):
#   fixed masks + W = exact weight            -> must be SAT    (a genuine trail is not excluded)
#   fixed masks + W = weight - 2              -> must be UNSAT  (weight not under-counted)
#   + --win a-b:s:s / a-b:s+2:W               -> SAT / UNSAT    (window encoding exact)
#   + --win nk-k:c:c / nk-k:c+1:32            -> SAT / UNSAT    (active-count encoding exact)
#   one gamma bit flipped                      -> must be UNSAT  (negative control: the harness can see a broken trail)
import os, random, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_trail as G

design, proj, kissat, work, N = sys.argv[1:6]
N = int(N); seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
labc = sys.argv[7] if len(sys.argv) > 7 else None
os.makedirs(work, exist_ok=True)
env = G.setup(design); rnd = random.Random(seed)
BS = {6: '0,12,24,52,72', 7: '0,12,24,52,72,104', 8: '0,12,24,52,72,104,108'}

def fixes(t):
    R, g = t['R'], t['g']; out = [f"ASSERT(m_input_000 = 0hex{(g[0] << 64) | g[1]:032x});"]
    for k in range(1, R + 1):
        o = 23 * (k - 1); r = t['rounds'][k - 1]
        out += [f"ASSERT(m_xor_{20 + o:03d} = 0hex{g[k]:016x});",
                f"ASSERT(m_rotate_{4 + o:03d} = 0hex{r['uA']:016x});", f"ASSERT(m_sbox_layer_{5 + o:03d} = 0hex{r['vA']:016x});",
                f"ASSERT(m_rotate_{6 + o:03d} = 0hex{r['uB']:016x});", f"ASSERT(m_sbox_layer_{7 + o:03d} = 0hex{r['vB']:016x});"]
    return out

def root(R, W, j, tag):
    d = f'{work}/{tag}'
    if not os.path.exists(f'{d}/roots.tsv'):
        subprocess.run([sys.executable, '-I', f'{proj}/scripts/gen78.py', str(R), str(W), d, '--types', '1' * R, '--B', BS[R]],
                       check=True, capture_output=True)
    return open(f'{d}/roots/t{"1" * R}_j{j:02d}.cvc', encoding='utf8').read()

def solve(cvc_text, R, wins, c2c, name):
    cvc, cnf = f'{work}/{name}.cvc', f'{work}/{name}.cnf'
    open(cvc, 'w', encoding='utf8').write(cvc_text)
    args = [sys.executable, '-I', c2c, cvc, cnf, '--matsui', BS[R]] + (['--win', wins] if wins else [])
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode: return 'GENERR ' + p.stderr[-200:]
    k = subprocess.run([kissat, '-q', cnf], capture_output=True, text=True).returncode
    for f in (cvc, cnf): os.remove(f)
    return {10: 'SAT', 20: 'UNSAT'}.get(k, f'rc{k}')

bad = 0; n = 0
c2cs = [('hpc', f'{proj}/scripts/cvc2cnf.py')] + ([('lab', labc)] if labc else [])
for R in (6, 7, 8):
    for i in range(N):
        t = None
        while t is None: t = G.random_trail(env, R, rnd, rnd.choice([1, 2, 3, 4, 8, 12, 15, 16]))
        G.check(env, t)
        w = [r['w'] for r in t['rounds']]
        if w[0] > w[-1]: t = G.reverse(t); G.check(env, t)          # palindromic type 1..1: o1,R needs rw_1 <= rw_R
        j, r = G.normal_class(t['g'][1]); t = G.rotate(t, r); G.check(env, t)
        W = t['total']; rw = [x['w'] for x in t['rounds']]; ac = [x['act'] for x in t['rounds']]
        a = rnd.randint(1, R); b = rnd.randint(a, R); s = sum(rw[a - 1:b]); kk = rnd.randint(1, R); c = ac[kk - 1]
        base = root(R, W, j, f'r{R}_w{W}')
        low = root(R, W - 2, j, f'r{R}_w{W - 2}')
        fx = '\n'.join(fixes(t)) + '\nQUERY(FALSE);'
        put = lambda code, extra=fx: code.replace('QUERY(FALSE);', extra)
        bt = dict(t); bt['g'] = dict(t['g']); kb = rnd.randint(2, R); bt['g'][kb] ^= 1 << rnd.randrange(64)
        cases = [('exact W', put(base), None, 'SAT'), ('W-2', put(low), None, 'UNSAT'),
                 (f'win {a}-{b}={s}', put(base), f'{a}-{b}:{s}:{s}', 'SAT'), (f'win {a}-{b}>={s + 2}', put(base), f'{a}-{b}:{s + 2}:{W}', 'UNSAT'),
                 (f'n{kk}={c}', put(base), f'n{kk}-{kk}:{c}:{c}', 'SAT')]
        if c < 32: cases.append((f'n{kk}>={c + 1}', put(base), f'n{kk}-{kk}:{c + 1}:32', 'UNSAT'))
        cases.append((f'flip gamma_{kb}', put(base, '\n'.join(fixes(bt)) + '\nQUERY(FALSE);'), None, 'UNSAT'))
        for tag, c2c in c2cs:
            if tag == 'lab' and R != 6: continue
            res = []
            for name, code, wins, exp in cases:
                if tag == 'lab' and wins and wins.startswith('n'): continue      # lab 6-round translator has no active-count window
                got = solve(code, R, wins, c2c, f'{tag}_r{R}_{i}'); n += 1
                ok = got == exp; bad += not ok
                res.append(f'{name}:{got}{"" if ok else " <-- expected " + exp}')
            print(f'[{tag}] R={R} trail {i}: W={W} class j={j} rw={rw}  ' + '; '.join(res), flush=True)
print(f'== {n} solver checks, {bad} unexpected')
sys.exit(1 if bad else 0)
