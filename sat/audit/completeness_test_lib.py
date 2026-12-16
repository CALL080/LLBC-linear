# shared helpers for type_test.py (same logic as in completeness_test.py)
import os, subprocess, sys
BS = {6: '0,12,24,52,72', 7: '0,12,24,52,72,104', 8: '0,12,24,52,72,104,108'}

def fixes(t):
    R, g = t['R'], t['g']; out = [f"ASSERT(m_input_000 = 0hex{(g[0] << 64) | g[1]:032x});"]
    for k in range(1, R + 1):
        o = 23 * (k - 1); r = t['rounds'][k - 1]
        out += [f"ASSERT(m_xor_{20 + o:03d} = 0hex{g[k]:016x});",
                f"ASSERT(m_rotate_{4 + o:03d} = 0hex{r['uA']:016x});", f"ASSERT(m_sbox_layer_{5 + o:03d} = 0hex{r['vA']:016x});",
                f"ASSERT(m_rotate_{6 + o:03d} = 0hex{r['uB']:016x});", f"ASSERT(m_sbox_layer_{7 + o:03d} = 0hex{r['vB']:016x});"]
    return out

def root(proj, work, R, W, s, j):
    d = f'{work}/root_{s}_w{W}'
    if not os.path.exists(f'{d}/roots.tsv'):
        subprocess.run([sys.executable, '-I', f'{proj}/scripts/gen78.py', str(R), str(W), d, '--types', s, '--B', BS[R]],
                       check=True, capture_output=True)
    return open(f'{d}/roots/t{s}_j{j:02d}.cvc', encoding='utf8').read()

def _run(cvc_text, R, wins, c2c, kissat, work, name, keep):
    cvc, cnf, mp, sol = (f'{work}/{name}.{e}' for e in ('cvc', 'cnf', 'map', 'sol'))
    open(cvc, 'w', encoding='utf8').write(cvc_text)
    args = [sys.executable, '-I', c2c, cvc, cnf, '--matsui', BS[R]] + (['--map', mp] if keep else []) + (['--win', wins] if wins else [])
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode: return 'GENERR ' + p.stderr[-200:]
    with open(sol, 'w') as o:
        k = subprocess.run([kissat, '-q', cnf], stdout=o, stderr=subprocess.DEVNULL).returncode
    for f in (cvc, cnf) + (() if keep else (sol,)):
        try: os.remove(f)
        except FileNotFoundError: pass
    return {10: 'SAT', 20: 'UNSAT'}.get(k, f'rc{k}')

def solve(cvc_text, R, wins, c2c, kissat, work, name): return _run(cvc_text, R, wins, c2c, kissat, work, name, False)
def solve_keep(cvc_text, R, wins, c2c, kissat, work, name): return _run(cvc_text, R, wins, c2c, kissat, work, name, True)
def cleanup(work, name):
    for e in ('map', 'sol'):
        try: os.remove(f'{work}/{name}.{e}')
        except FileNotFoundError: pass
