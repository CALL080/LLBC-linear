# Case-split completeness for types with inactive rounds.
#   1. get a trail of type s from the BASE model with only the type fixed (gamma_k = 0 / != 0) and a large W,
#      plus a random sparse value for the first active gamma (to vary the trail); decode it
#   2. re-check it independently (gen_trail.check) -> it is a genuine trail
#   3. normalise it as the case split assumes (reverse if the type is a palindrome and rw_first > rw_last; rotate the first
#      active gamma into its normal-form class j), build the ROOT of type s with W = its weight (gen78.py, all implications),
#      fix the masks -> must be SAT; W-2 -> must be UNSAT
#   python3 -I type_test.py <design.json> <project dir> <kissat> <workdir> <R> <types,comma> <trails per type> [seed] [lab cvc2cnf]
import os, random, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_trail as G
import completeness_test_lib as C

design, proj, kissat, work, R, types, N = sys.argv[1:8]
R, N = int(R), int(N); seed = int(sys.argv[8]) if len(sys.argv) > 8 else 1
labc = sys.argv[9] if len(sys.argv) > 9 else None
os.makedirs(work, exist_ok=True)
env = G.setup(design); rnd = random.Random(seed)
BIG = 800
base = open(f'{proj}/base/r{R}.cvc', encoding='utf8').read()

def type_only(s, extra):
    code = re.sub(r"ASSERT\(BVLE\(total_weight, 0hex[0-9a-f]+\)\);", f"ASSERT(BVLE(total_weight, 0hex{BIG:04x}));", base)
    asr = [f"ASSERT({'NOT(' if c == '1' else ''}m_xor_{20 + 23 * (k - 1):03d} = 0hex{'0' * 16}{')' if c == '1' else ''});"
           for k, c in enumerate(s, 1)]
    return code.replace('QUERY(FALSE);', '\n'.join(asr + extra) + '\nQUERY(FALSE);')

def decode_trail(model_txt, R):
    val = {m.group(1): int(m.group(2), 16) for m in re.finditer(r'ASSERT\(\s*(\w+)\s*=\s*0hex([0-9A-Fa-f]+)\s*\);', model_txt)}
    inp = val['m_input_000']; g = {0: inp >> 64, 1: inp & G.M64}
    rounds = []
    for k in range(1, R + 1):
        o = 23 * (k - 1); g[k] = val[f'm_xor_{20 + o:03d}']
        rounds.append(dict(uA=val[f'm_rotate_{4 + o:03d}'], vA=val[f'm_sbox_layer_{5 + o:03d}'],
                           uB=val[f'm_rotate_{6 + o:03d}'], vB=val[f'm_sbox_layer_{7 + o:03d}']))
    out = [v for n, v in val.items() if re.fullmatch(r'm_output_\d+', n)][0]
    assert out >> 64 == g[R]; g[R + 1] = out & G.M64
    for r in rounds:
        r['w'] = sum(env['W'][n, G.nib(u, i), G.nib(v, i)] for n, u, v in (('SA', r['uA'], r['vA']), ('SB', r['uB'], r['vB'])) for i in range(16))
        r['act'] = sum(1 for u, v in ((r['uA'], r['vA']), (r['uB'], r['vB'])) for i in range(16) if G.nib(u, i) or G.nib(v, i))
    return dict(R=R, g=g, rounds=rounds, total=sum(r['w'] for r in rounds))

bad = n = 0
for s in types.split(','):
    act = [k for k in range(1, R + 1) if s[k - 1] == '1']; a0 = act[0]
    got_trails = 0; tries = 0
    while got_trails < N and tries < 6 * N:
        tries += 1
        pos = rnd.sample(range(16), rnd.choice([1, 2, 3, 4, 6, 8, 16]))
        gv = sum(rnd.randint(1, 15) << 4 * p for p in pos)
        # after 3 failed random first-gammas (types with an isolated active round '010' restrict gamma strongly),
        # let the solver choose freely
        fix = [f"ASSERT(m_xor_{20 + 23 * (a0 - 1):03d} = 0hex{gv:016x});"] if tries <= 3 else []
        cvc = type_only(s, fix)
        tag = f't{s}_{tries}'
        res = C.solve_keep(cvc, R, None, f'{proj}/scripts/cvc2cnf.py', kissat, work, tag)
        if res != 'SAT': print(f'  {s}: random first gamma {gv:016x} -> {res} (retry)', flush=True); continue
        model = subprocess.run([sys.executable, '-I', f'{proj}/scripts/cvc2cnf.py', '--decode', f'{work}/{tag}.map', f'{work}/{tag}.sol'],
                               capture_output=True, text=True, check=True).stdout
        C.cleanup(work, tag)
        t = decode_trail(model, R); G.check(env, t)
        assert all((t['g'][k] != 0) == (s[k - 1] == '1') for k in range(1, R + 1))
        rw = [x['w'] for x in t['rounds']]
        if s == s[::-1] and rw[a0 - 1] > rw[act[-1] - 1]: t = G.reverse(t); G.check(env, t)
        j, r = G.normal_class(t['g'][a0]); t = G.rotate(t, r); G.check(env, t)
        W = t['total']; rw = [x['w'] for x in t['rounds']]
        fx = '\n'.join(C.fixes(t)) + '\nQUERY(FALSE);'
        out = []
        for c2tag, c2c in [('hpc', f'{proj}/scripts/cvc2cnf.py')] + ([('lab', labc)] if labc and R == 6 else []):
            for WW, exp in ((W, 'SAT'), (W - 2, 'UNSAT')):
                code = C.root(proj, work, R, WW, s, j).replace('QUERY(FALSE);', fx)
                got = C.solve(code, R, None, c2c, kissat, work, f'{c2tag}_{tag}'); n += 1
                ok = got == exp; bad += not ok
                out.append(f'{c2tag} W={WW}:{got}{"" if ok else " <-- expected " + exp}')
        print(f'{s} trail {got_trails}: weight {W} class j={j} rw={rw}  ' + '; '.join(out), flush=True)
        got_trails += 1
print(f'== R={R}: {n} solver checks, {bad} unexpected')
sys.exit(1 if bad else 0)
