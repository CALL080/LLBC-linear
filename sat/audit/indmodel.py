# Independent CNF model of R-round LLBC-128 linear trails, written from design.json only
# (no kit CVC, no cvc2cnf.py / cvcmod.py). Uses gen_trail.setup() for the design read-out (MixWord transpose, LAT).
#
# Variables per trail: gamma_0 .. gamma_{R+1} (64 bits each; gamma_0 = input L mask, gamma_{R+1} = output R mask, both free),
#   per round k: uA_k, vA_k (SA side, input after rotl19 / output), uB_k, vB_k (SB side, input after rotl3 / output),
#   per S-box: a (active: (u,v) != 0 -> weight >= 2), h (heavy: |LAT| = 2 -> weight 4).  weight = 2a + 2h.
# Constraints:
#   (vB_k, vA_k) = MixWord^T(gamma_k)                         (parity chains)
#   rotr19(uA_k) ^ rotr3(uB_k) = gamma_{k-1} ^ gamma_{k+1}     (per bit, 4-term XOR)
#   per S-box: (u, v) has LAT != 0, and a, h as defined        (one clause per (u,v) pattern, 256 per S-box)
#   sum(a + h) <= W/2                                          (Sinz sequential counter)
#   type s: gamma_k = 0 (units) / gamma_k != 0 (one clause);  no type: some gamma_1..gamma_R != 0
import itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_trail as G

class CNF:
    def __init__(s): s.n = 0; s.cl = []
    def new(s, k=1):
        s.n += k; return list(range(s.n - k + 1, s.n + 1))
    def add(s, c): s.cl.append(list(c))
    def xor_eq(s, lits, rhs):
        """XOR of variables (positive ints) == rhs (0/1), via a chain of 3-input XOR definitions"""
        if not lits:
            if rhs: s.add([])                                  # unsatisfiable on purpose
            return
        cur = lits[0]
        for x in lits[1:]:
            t = s.new()[0]                                     # t = cur ^ x
            s.add([-t, cur, x]); s.add([-t, -cur, -x]); s.add([t, -cur, x]); s.add([t, cur, -x])
            cur = t
        s.add([cur] if rhs else [-cur])
    def atmost(s, xs, K):
        """Sinz sequential counter: sum(xs) <= K"""
        n = len(xs)
        if K >= n: return
        if K == 0:
            for x in xs: s.add([-x])
            return
        R = [s.new(K) for _ in range(n)]                       # R[i][j] : at least j+1 of xs[0..i] are true
        s.add([-xs[0], R[0][0]])
        for j in range(1, K): s.add([-R[0][j]])
        for i in range(1, n):
            s.add([-xs[i], R[i][0]]); s.add([-R[i - 1][0], R[i][0]])
            for j in range(1, K):
                s.add([-xs[i], -R[i - 1][j - 1], R[i][j]]); s.add([-R[i - 1][j], R[i][j]])
            s.add([-xs[i], -R[i - 1][K - 1]])
    def dimacs(s):
        return f'p cnf {s.n} {len(s.cl)}\n' + ''.join(' '.join(map(str, c)) + ' 0\n' for c in s.cl)

def sbox_clauses(f, name, env, u, v):
    """u, v: 4 variable ids (bit 0..3). returns (a, h)"""
    a, h = f.new(2)
    for uu in range(16):
        for vv in range(16):
            pat = [(-u[b] if uu >> b & 1 else u[b]) for b in range(4)] + [(-v[b] if vv >> b & 1 else v[b]) for b in range(4)]
            w = env['W'].get((name, uu, vv))
            if w is None: f.add(pat)                           # LAT = 0: forbidden
            else:
                f.add(pat + ([a] if w >= 2 else [-a])); f.add(pat + ([h] if w == 4 else [-h]))
    return a, h

def build(env, R, W, typ=None, fix=None, B=None, D=None):
    """returns (CNF, vars). fix: optional dict of masks to pin (for self-tests).
    B: optional {r: min weight of r-round trails} ALREADY RE-DERIVED WITH THIS MODEL; adds Matsui windows (implications):
       every window i..j (shorter than R): sum >= B[len], and sum <= W - B[i-1] - B[R-j]
    D: optional {sub-type pattern: min weight} ALREADY RE-DERIVED WITH THIS MODEL (only with typ): every window x..y
       (shorter than R) whose pattern typ[x-1:y] is in D gets sum >= D[pattern]  (implication: a sub-trail of
       consecutive rounds is itself a trail of those rounds with free boundary masks)"""
    f = CNF(); V = {}
    g = {k: f.new(64) for k in range(R + 2)}
    wv = []; rv = {}
    for k in range(1, R + 1):
        uA, vA, uB, vB = (f.new(64) for _ in range(4)); V[k] = dict(uA=uA, vA=vA, uB=uB, vB=vB)
        # (vB, vA) = MT(gamma_k): bit i of vB = parity(gamma & colX[i]) etc.  colX/colY recomputed from mt on unit masks
        for i in range(64):
            for out, side in ((vB, 0), (vA, 1)):
                mask = env['rowmask'][side][i]
                f.xor_eq([out[i]] + [g[k][b] for b in range(64) if mask >> b & 1], 0)
        for i in range(64):                                    # rotr(x, r) bit i = x bit (i + r) mod 64
            f.xor_eq([uA[(i + env['ra']) % 64], uB[(i + env['rb']) % 64], g[k - 1][i], g[k + 1][i]], 0)
        for i in range(16):
            for name, u, v in (('SA', uA, vA), ('SB', uB, vB)):
                a, h = sbox_clauses(f, name, env, u[4 * i:4 * i + 4], v[4 * i:4 * i + 4]); wv += [a, h]
                rv.setdefault(k, []).extend([a, h])
    f.atmost(wv, W // 2)
    if B:
        Bx = lambda r: 0 if r <= 1 else B.get(r)
        for i in range(1, R + 1):
            for j in range(i, R + 1):
                L = j - i + 1
                if L == R: continue
                xs = [x for k in range(i, j + 1) for x in rv[k]]
                if Bx(L): f.atmost([-x for x in xs], len(xs) - Bx(L) // 2)          # sum >= B_L
                pre, suf = Bx(i - 1), Bx(R - j)
                if pre is not None and suf is not None and pre + suf > 0:
                    f.atmost(xs, (W - pre - suf) // 2)                               # sum <= W - B_pre - B_suf
    if D and typ:
        for i in range(1, R + 1):
            for j in range(i, R + 1):
                p = typ[i - 1:j]
                if j - i + 1 == R or p not in D or '1' not in p: continue
                xs = [x for k in range(i, j + 1) for x in rv[k]]
                f.atmost([-x for x in xs], len(xs) - D[p] // 2)                       # sum >= D[p]
    if typ is None: f.add([g[k][b] for k in range(1, R + 1) for b in range(64)])
    else:
        assert len(typ) == R
        for k, c in enumerate(typ, 1):
            if c == '1': f.add(g[k])
            else:
                for b in range(64): f.add([-g[k][b]])
    if fix:
        def pin(vs, x):
            for b in range(64): f.add([vs[b] if x >> b & 1 else -vs[b]])
        for k, x in fix['g'].items(): pin(g[k], x)
        for k in range(1, R + 1):
            r = fix['rounds'][k - 1]
            for n in ('uA', 'vA', 'uB', 'vB'): pin(V[k][n], r[n])
    return f, dict(g=g, V=V)

def env_ind(design):
    env = G.setup(design)
    # row masks of MT: bit i of the X (resp. Y) output mask = parity(gamma & row), from mt() on unit vectors (MT is linear)
    rows = [[0] * 64, [0] * 64]
    for b in range(64):
        x, y = env['mt'](1 << b)
        for i in range(64):
            if x >> i & 1: rows[0][i] |= 1 << b
            if y >> i & 1: rows[1][i] |= 1 << b
    env['rowmask'] = rows
    return env

def selftest(env):
    import random
    # 1. S-box clauses: exhaustive over (u, v, a, h)
    for name in ('SA', 'SB'):
        f = CNF(); u = f.new(4); v = f.new(4); a, h = sbox_clauses(f, name, env, u, v)
        for uu, vv, aa, hh in itertools.product(range(16), range(16), (0, 1), (0, 1)):
            asg = {u[b]: uu >> b & 1 for b in range(4)}; asg.update({v[b]: vv >> b & 1 for b in range(4)}); asg[a] = aa; asg[h] = hh
            ok = all(any((l > 0) == bool(asg[abs(l)]) for l in c) for c in f.cl)
            w = env['W'].get((name, uu, vv))
            exp = w is not None and aa == (w >= 2) and hh == (w == 4)
            assert ok == exp, (name, uu, vv, aa, hh)
    # 2. counter: exhaustive for small n, K (assignment of xs; aux by brute force, so only n*K <= 12;
    #    large n is exercised end-to-end by the pinned-trail tests: exact W SAT, W-2 UNSAT)
    for n in range(1, 7):
        for K in range(0, n + 1):
            if n * K > 12 and K < n: continue
            f = CNF(); xs = f.new(n); f.atmost(xs, K); aux = list(range(n + 1, f.n + 1))
            for bits in itertools.product((0, 1), repeat=n):
                sat = False
                for ab in itertools.product((0, 1), repeat=len(aux)):
                    asg = dict(zip(xs, bits)); asg.update(zip(aux, ab))
                    if all(any((l > 0) == bool(asg[abs(l)]) for l in c) for c in f.cl): sat = True; break
                assert sat == (sum(bits) <= K), (n, K, bits)
    # 3. xor_eq: exhaustive for up to 4 inputs
    for m in range(1, 5):
        for rhs in (0, 1):
            f = CNF(); xs = f.new(m); f.xor_eq(xs, rhs); aux = list(range(m + 1, f.n + 1))
            for bits in itertools.product((0, 1), repeat=m):
                sat = any(all(any((l > 0) == bool({**dict(zip(xs, bits)), **dict(zip(aux, ab))}[abs(l)]) for l in c) for c in f.cl)
                          for ab in itertools.product((0, 1), repeat=len(aux)))
                assert sat == (sum(bits) % 2 == rhs)
    # 4. MT rows agree with mt()
    for _ in range(200):
        gg = random.getrandbits(64); x, y = env['mt'](gg)
        assert all((G.par(gg & env['rowmask'][0][i]) == (x >> i & 1)) and (G.par(gg & env['rowmask'][1][i]) == (y >> i & 1)) for i in range(64))
    print('selftest OK: S-box clauses (2 x 1024 points), counter (n<=6 exhaustive), xor chains, MT rows')
