# Best differential characteristic of LLBC-128-128 for a FIXED key (figures' MixWord order), by SAT.
# Exact cell model: S1 cell i and S2 cell i+4 read the same 4 bits u; for the key cell e the transition d -> (b1, b2) has
#   n = #{u : S1(u)^S1(u^d) = b1 and S2(u^e)^S2(u^e^d) = b2} solutions, probability n/16 (rounds are treated as independent).
# Integer weight of a cell: 0 (d = 0), 1 (n = 8), 2 (n = 4 or 6), 3 (n = 2)  ->  probability of the characteristic >= 2^-(integer weight).
# Keys: real key schedule (llbc_ks.py), RC position LLBC_RC = hi | lo | none, rounds t0 .. t0+R-1.
#   python3 -I diff_fk_sat.py <directory of llbc_ks.py (this directory)> <solver binary> <tmp dir> <out tsv> <R> <first key seed> <number of keys> <processes> [budget s] [t0]
# Per key: descend on the integer weight until UNSAT (proven minimum) or until the budget of one solver call is exceeded (not proven).
# Special seeds: "K0hex:K1hex" instead of the first seed runs that single master key.
import sys, os, math, random, subprocess, time, multiprocessing
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
ref, solver, tmp, outp, R = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
seed0, nkeys, procs = sys.argv[6], int(sys.argv[7]), int(sys.argv[8])
BUDGET = int(sys.argv[9]) if len(sys.argv) > 9 else 0
T0 = int(sys.argv[10]) if len(sys.argv) > 10 else 0
sys.path.insert(0, ref)
import llbc_ks as D
GM = D.G_matrix(64, 'msb')
def Gv(x): return sum((bin(GM[b] & x).count('1') & 1) << b for b in range(64))
RCPOS = os.environ.get('LLBC_RC', 'hi')
def RC(t):
    if RCPOS == 'none': return 0
    v = 0x243F6A88; t %= 32; v = ((v << t) | (v >> (32 - t))) & 0xFFFFFFFF if t else v
    return v if RCPOS == 'lo' else v << 32
def roundkeys(x):
    K = [x & cl.M64, x >> 64]
    while len(K) < T0 + R + 2: K.append(Gv(Gv(K[-1])) ^ K[-2] ^ RC(len(K) - 2))
    return [K[t + 1] ^ RC(t) for t in range(T0, T0 + R)], [K[t] for t in range(T0, T0 + R)]
S1, S2 = cl.S1, cl.S2
def ncount(e, d, b1, b2): return sum(1 for u in range(16) if S1[u] ^ S1[u ^ d] == b1 and S2[u ^ e] ^ S2[u ^ e ^ d] == b2)
def iw(n): return 0 if n == 16 else 1 if n >= 8 else 2 if n >= 4 else 3
DD1 = [[sum(1 for u in range(16) if S1[u] ^ S1[u ^ d] == b) for b in range(16)] for d in range(16)]
DD2 = [[sum(1 for u in range(16) if S2[u] ^ S2[u ^ d] == b) for b in range(16)] for d in range(16)]
def template(e):
    """clauses over local slots 0..3 = d, 4..7 = b1, 8..11 = b2, 12..14 = p1..p3; literal = (slot, sign)"""
    cls = []
    def forbid(vals, extra=None):   # vals: list of (first slot, 4-bit value)
        c = [(s + j, 0 if v >> j & 1 else 1) for s, v in vals for j in range(4)]
        cls.append(c + ([extra] if extra else []))
    for d in range(16):
        for b in range(16):
            if DD1[d][b] == 0: forbid([(0, d), (4, b)])
            if DD2[d][b] == 0: forbid([(0, d), (8, b)])
        for b1 in range(16):
            for b2 in range(16):
                if DD1[d][b1] == 0 or DD2[d][b2] == 0: continue
                n = ncount(e, d, b1, b2)
                if n == 0: forbid([(0, d), (4, b1), (8, b2)]); continue
                assert n == 16 or n <= 8
                if iw(n) >= 2: forbid([(0, d), (4, b1), (8, b2)], (13, 1))
                if iw(n) >= 3: forbid([(0, d), (4, b1), (8, b2)], (14, 1))
    for j in range(4): cls.append([(j, 0), (12, 1)])   # d != 0 -> p1
    return cls
TPL = [template(e) for e in range(16)]
def build(khi, cap):
    nv = [0]; cls = []
    def new(n): nv[0] += n; return list(range(nv[0] - n + 1, nv[0] + 1))
    def xor2(z, x, y):
        for a, b, c in zip(z, x, y): cls.extend(([-a, b, c], [a, -b, c], [a, b, -c], [-a, -b, -c]))
    def rolv(x, k): return [x[(j - k) % 64] for j in range(64)]
    L = [new(64)]; R0 = new(64); P = []; S1o = []; S2o = []
    for t in range(R):
        s1 = new(64); s2 = new(64); S1o.append(s1); S2o.append(s2); U = rolv(L[t], 3)
        for i in range(16):
            m = (i + 4) % 16; e = cl.nib(cl.rol(khi[t], 19), m); p = new(3); P += p
            slot = U[4 * i:4 * i + 4] + s1[4 * i:4 * i + 4] + s2[4 * m:4 * m + 4] + p
            for c in TPL[e]: cls.append([slot[s] if sg else -slot[s] for s, sg in c])
        m1 = new(64); xor2(m1, s1, s2); m2 = new(64); xor2(m2, rolv(m1, 3), s2); m3 = new(64); xor2(m3, rolv(m2, 19), m1)
        m4 = new(64); xor2(m4, rolv(m3, 3), m2); m5 = new(64); xor2(m5, rolv(m4, 19), m3); F = new(64); xor2(F, m4, m5)
        nxt = new(64); xor2(nxt, F, R0 if t == 0 else L[t - 1]); L.append(nxt)
    cls.append(L[0] + R0)
    K = cap + 1; prev = None; outs = None   # sequential counter: s[j] = at least j+1 of the inputs so far
    for x in P:
        cur = new(K); cls.append([-x, cur[0]])
        if prev:
            for j in range(K): cls.append([-prev[j], cur[j]])
            for j in range(1, K): cls.append([-x, -prev[j - 1], cur[j]])
        prev = cur
    return nv[0], cls, L, R0, S1o, S2o, prev
def val(model, vs): return sum(1 << j for j, v in enumerate(vs) if model[v])
def solve(path, nv, cls, units):
    with open(path, 'w') as f:
        f.write(f'p cnf {nv} {len(cls) + len(units)}\n'); f.write(''.join(' '.join(map(str, c)) + ' 0\n' for c in cls)); f.write(''.join(f'{u} 0\n' for u in units))
    cmd = [solver, '-q'] + (['-t', str(BUDGET)] if BUDGET else []) + [path]
    r = subprocess.run(cmd, capture_output=True, text=True); model = None
    if r.returncode == 10:
        model = [False] * (nv + 1)
        for l in r.stdout.splitlines():
            if l.startswith('v'):
                for tok in l.split()[1:]:
                    v = int(tok)
                    if v > 0: model[v] = True
    return r.returncode, model
def evaluate(khi, Ls, R0v, s1s, s2s):
    """independent check with the cipher's own components; returns (integer weight, exact log2 probability, active cells) or raises"""
    w = 0; lg = 0.0; act = 0; rng = random.Random(7)
    for t in range(R):
        assert cl.mixword(s2s[t], s1s[t]) ^ (R0v if t == 0 else Ls[t - 1]) == Ls[t + 1], 'linear layer'
        base = rng.getrandbits(64)
        for i in range(16):
            m = (i + 4) % 16; d = cl.nib(cl.rol(Ls[t], 3), i)
            if d == 0: assert cl.nib(s1s[t], i) == 0 and cl.nib(s2s[t], m) == 0; continue
            n = 0
            for u in range(16):   # vary the 4 bits of L that cell i reads, through the real rotations and S-box layers
                x = cl.ror((cl.rol(base, 3) & ~(15 << 4 * i)) | (u << 4 * i), 3); y = x ^ Ls[t]
                a1 = cl.sbox(cl.rol(x, 3), S1) ^ cl.sbox(cl.rol(y, 3), S1); a2 = cl.sbox(cl.rol(x ^ khi[t], 19), S2) ^ cl.sbox(cl.rol(y ^ khi[t], 19), S2)
                n += cl.nib(a1, i) == cl.nib(s1s[t], i) and cl.nib(a2, m) == cl.nib(s2s[t], m)
            assert n > 0, 'impossible cell'
            w += iw(n); lg += math.log2(n / 16); act += 1
    return w, lg, act
PATF = os.environ.get('LLBC_PAT'); PATOFF = int(os.environ.get('LLBC_PATOFF', 0))
def job_pat(arg):
    """Restricted search (upper bounds only, never a proof of a minimum): S-box cells that are inactive in rounds PATOFF.. of the
    characteristic file LLBC_PAT (rotated by s cells, s = 0..15) are forced to zero difference; values in the other cells are free."""
    import json
    idx, x = arg; khi, klo = roundkeys(x); cap = int(os.environ.get('LLBC_CAP', 127)); t_start = time.time()
    Lp = [int(v, 16) for v in json.load(open(PATF))['L']][PATOFF:PATOFF + R]; assert len(Lp) == R
    nact = [sum(1 for i in range(16) if cl.nib(cl.rol(v, 3), i)) for v in Lp]; PATMAX = int(os.environ.get('LLBC_PATMAX', 99))   # rounds with more active cells than PATMAX stay free
    nv, cls, L, R0, S1o, S2o, cnt = build(khi, cap); path = f'{tmp}/fkp_R{R}_{idx}.cnf'
    best = None; calls = 0; per = []
    for s in range(16 if PATMAX > 0 else 1):   # PATMAX = 0 fixes only the all-zero rounds, which do not depend on the rotation
        zero = []
        for t in range(R):
            U = [L[t][(j - 3) % 64] for j in range(64)]; up = cl.rol(Lp[t], 3 + 4 * s)
            for i in range(16):
                if cl.nib(up, i) == 0 and nact[t] <= PATMAX: zero += [-v for v in U[4 * i:4 * i + 4]]
        W = cap; rb = None; mark = ''
        while W >= 0:
            rc, model = solve(path, nv, cls, zero + [-cnt[W]]); calls += 1
            if rc == 20: break
            if rc != 10: mark = '?'; break
            Ls = [val(model, v) for v in L]; R0v = val(model, R0); s1s = [val(model, v) for v in S1o]; s2s = [val(model, v) for v in S2o]
            w, lg, act = evaluate(khi, Ls, R0v, s1s, s2s); assert w <= W
            for t in range(R): assert nact[t] > PATMAX or all(cl.nib(cl.rol(Ls[t], 3), i) == 0 for i in range(16) if cl.nib(cl.rol(Lp[t], 3 + 4 * s), i) == 0)
            rb = w; W = w - 1
            if best is None or w < best[0]: best = (w, lg, act, Ls, R0v, s)
        per.append(('-' if rb is None else str(rb)) + mark)
    try: os.remove(path)
    except OSError: pass
    line = f'{idx}\t{x & cl.M64:016x}\t{x >> 64:016x}\t{R}\t{T0}\t{RCPOS}\tpattern {os.path.basename(PATF)}+{PATOFF} max{PATMAX}\t' + (f'{best[0]}\t{best[1]:.2f}\t{best[2]}\t{best[4]:016x}\t' + ' '.join(f'{v:016x}' for v in best[3]) + f'\t{best[5]}' if best else '-\t-\t-\t-\t-\t-') + '\t' + ' '.join(per) + f'\t{calls}\t{time.time() - t_start:.0f}'
    with open(outp, 'a') as f: f.write(line + '\n')
    return line
def job(arg):
    if PATF: return job_pat(arg)
    idx, x = arg; khi, klo = roundkeys(x); cap = int(os.environ.get('LLBC_CAP', min(48 * R, 127))); t_start = time.time()
    nv, cls, L, R0, S1o, S2o, cnt = build(khi, cap); path = f'{tmp}/fk_R{R}_{idx}.cnf'
    ZERO = [int(v) for v in os.environ.get('LLBC_ZERO', '').split(',') if v]; Z = [-v for j in ZERO for v in L[j]]; tag = f' [restricted: L_{ZERO} = 0]' if ZERO else ''
    best = None; W = cap; status = 'none<=cap'; calls = 0   # LLBC_ZERO: rounds whose input difference is forced to zero (upper bounds only)
    while W >= 0:
        rc, model = solve(path, nv, cls, Z + [-cnt[W]]); calls += 1
        if rc == 20: status = 'proven' if best else 'none<=cap(proven)'; break
        if rc != 10: status = 'not proven (budget)' if best else 'unknown (budget)'; break
        Ls = [val(model, v) for v in L]; R0v = val(model, R0); s1s = [val(model, v) for v in S1o]; s2s = [val(model, v) for v in S2o]
        w, lg, act = evaluate(khi, Ls, R0v, s1s, s2s); assert w <= W
        best = (w, lg, act, Ls, R0v); W = w - 1; status = 'proven'
    try: os.remove(path)
    except OSError: pass
    line = f'{idx}\t{x & cl.M64:016x}\t{x >> 64:016x}\t{R}\t{T0}\t{RCPOS}\t{status}{tag}\t' + (f'{best[0]}\t{best[1]:.2f}\t{best[2]}\t{best[4]:016x}\t' + ' '.join(f'{v:016x}' for v in best[3]) if best else '-\t-\t-\t-\t-') + f'\t{calls}\t{time.time() - t_start:.0f}'
    with open(outp, 'a') as f: f.write(line + '\n')
    return line
if __name__ == '__main__':
    if ':' in seed0: keys = [(seed0.replace(':', '_'), int(seed0.split(':')[0], 16) | int(seed0.split(':')[1], 16) << 64)]
    else: keys = [(s, random.Random(1000003 * s + 17).getrandbits(128)) for s in range(int(seed0), int(seed0) + nkeys)]
    if not os.path.exists(outp):
        open(outp, 'w').write('key\tK_0\tK_1\tR\tt0\tRC\tstatus\tinteger weight\texact log2 probability\tactive cells\tR_0 difference\tL_0..L_R differences\t' + ('best rotation\tbest weight per rotation (- none <= cap, ? budget)\t' if PATF else '') + 'solver calls\tseconds\n')
    os.makedirs(tmp, exist_ok=True)
    with multiprocessing.Pool(procs) as pool:
        for line in pool.imap_unordered(job, keys): print(line[:150], flush=True)
