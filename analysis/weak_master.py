# A master key (K_0, K_1) of LLBC-128-128 whose round keys put n cores of a mask in the best class, through the key schedule
# K_{j+2} = G^2(K_{j+1}) ^ K_j (round constants 0; round j uses klo = K_j, khi = K_{j+1}). Linear system over GF(2).
# Writes llbc_kr jobs for R = 2n+2 rounds (round 0 guessed, cores in rounds 2, 4, ..., 2n).
#   python3 -I weak_master.py <out dir> <name> <alpha hex> <directory of llbc_ks.py (this directory)> <n> <log2N> [seed]
import sys, os, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import core_lib as cl
out, name, alpha, ref, n, lg = sys.argv[1], sys.argv[2], int(sys.argv[3], 16), sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
rng = random.Random(int(sys.argv[7]) if len(sys.argv) > 7 else 1)
sys.path.insert(0, ref)
import llbc_ks as D
GM = D.G_matrix(64, 'msb')
def Gv(x): return sum((bin(GM[b] & x).count('1') & 1) << b for b in range(64))
def Gs(rows): return [__import__('functools').reduce(lambda p, q: p ^ q, [rows[i] for i in range(64) if GM[b] >> i & 1], 0) for b in range(64)]
R = 2 * n + 2
# symbolic round keys: bit b of K_j as a 128-bit mask over (K_0 bits 0..63, K_1 bits 64..127)
KS = [[1 << b for b in range(64)], [1 << (64 + b) for b in range(64)]]
while len(KS) < R + 1: KS.append([p ^ q for p, q in zip(Gs(Gs(KS[-1])), KS[-2])])
G = cl.groups(alpha); act = [m for m, (u, a, b) in enumerate(G) if a or b]
def solve(eqs):   # eqs: (mask, rhs) -> one random solution or None
    piv = {}
    for mask, rhs in eqs:
        for p, (pm, pr) in piv.items():
            if mask >> p & 1: mask ^= pm; rhs ^= pr
        if mask == 0:
            if rhs: return None
            continue
        p = mask.bit_length() - 1
        for q2 in list(piv):
            if piv[q2][0] >> p & 1: piv[q2] = (piv[q2][0] ^ mask, piv[q2][1] ^ rhs)
        piv[p] = (mask, rhs)
    x = 0
    for b in range(128):
        if b not in piv and rng.getrandbits(1): x |= 1 << b
    for p, (pm, pr) in piv.items():
        if (bin(pm & x & ~(1 << p)).count('1') + pr) & 1: x |= 1 << p
    return x, 128 - len(piv)
def add(piv, mask, rhs):   # add one equation to a reduced system; False if inconsistent
    for p, (pm, pr) in piv.items():
        if mask >> p & 1: mask ^= pm; rhs ^= pr
    if mask == 0: return rhs == 0
    p = mask.bit_length() - 1
    for q2 in list(piv):
        if piv[q2][0] >> p & 1: piv[q2] = (piv[q2][0] ^ mask, piv[q2][1] ^ rhs)
    piv[p] = (mask, rhs); return True
# Round constants: RC_t = RC_0 <<< t (32-bit rotation), RC_0 = 0x243F6A88; the design paper does not say where the 32 bits sit in the
# 64-bit word. LLBC_RC = 'none' (default) | 'lo' (bits 0..31) | 'hi' (bits 32..63). The S2 side of round t is keyed by K_{t+1} ^ RC_t.
RCPOS = os.environ.get('LLBC_RC', 'none')
def RC(t):
    if RCPOS == 'none': return 0
    v = 0x243F6A88; t %= 32; v = ((v << t) | (v >> (32 - t))) & 0xFFFFFFFF if t else v
    return v if RCPOS == 'lo' else v << 32
CST = [0, 0]                                   # K_j for the all-zero master key (affine part)
while len(CST) < R + 1: CST.append(Gv(Gv(CST[-1])) ^ CST[-2] ^ RC(len(CST) - 2))
EFF = [CST[i + 1] ^ RC(i) for i in range(R)]   # affine part of the effective S2-side key of round i
items = [(i, m) for i in range(2, R, 2) for m in act]
forms = lambda i, m: [KS[i + 1][(4 * m + j - 19) % 64] for j in range(4)]
cbit = lambda i, m, j: EFF[i] >> ((4 * m + j - 19) % 64) & 1
pv = {}
for i, m in items:
    for f in forms(i, m): add(pv, f, 0)
print(f'{4 * len(items)} key bits enter the {n} cores; rank over the master key = {len(pv)}')
opts = {m: sorted((-2 * math.log2(abs(v) / 16), k) for k, v in enumerate(cl.C[0][G[m][1]][G[m][2]]) if v) for m in act}
suf = [0.0] * (len(items) + 1)
for t in range(len(items) - 1, -1, -1): suf[t] = suf[t + 1] + opts[items[t][1]][0][0]
LIMIT = 2000000
def dfs(t, piv, w, W, cnt):
    if t == len(items): return piv
    i, m = items[t]
    for wk, k in opts[m]:
        if w + wk + suf[t + 1] > W + 1e-9: break
        cnt[0] += 1
        if cnt[0] > LIMIT: return None
        p2 = dict(piv)
        if all(add(p2, f, (k >> j & 1) ^ cbit(i, m, j)) for j, f in enumerate(forms(i, m))):
            r = dfs(t + 1, p2, w + wk, W, cnt)
            if r is not None: return r
    return None
W = suf[0]; exact = True
while True:
    cnt = [0]; r = dfs(0, {}, 0.0, W, cnt)
    if r is not None: break
    if cnt[0] > LIMIT: exact = False
    print(f'  total weight <= {W:.2f}: none ({"search cut off" if cnt[0] > LIMIT else "exhaustive"}, {min(cnt[0], LIMIT)} nodes)', flush=True)
    W += 2
print(f'found with total weight <= {W:.2f} ({"smaller bounds were exhausted" if exact else "not proven minimal"})')
eqs = list(r.values()); attempt = 0
x, free = solve(eqs); K = [x & cl.M64, x >> 64]
while len(K) < R + 1: K.append(Gv(Gv(K[-1])) ^ K[-2] ^ RC(len(K) - 2))
assert all(sum((bin(KS[j][b] & x).count('1') & 1) << b for b in range(64)) ^ CST[j] == K[j] for j in range(R + 1))
khi = [K[j + 1] ^ RC(j) for j in range(R)]; klo = [K[j] for j in range(R)]     # khi = effective S2-side key
print(f'round constants: {RCPOS}')
c = 1.0
for i in range(2, R, 2): c *= cl.corr_fixed(alpha, khi[i])
print(f'attempt {attempt}: {len(eqs)} conditions, {free} free bits (2^{free} master keys for this choice of nibbles)')
print(f'K_0 = {K[0]:016x}  K_1 = {K[1]:016x}   cores in rounds {list(range(2, R, 2))}: |corr| = {abs(c):.6e} (log2 corr^2 = {2 * math.log2(abs(c)):.2f})')
k0 = cl.key_nibbles(khi[0]); h = (len(act) + 1) // 2; jobs = []; info = ['tag\tR\tlog2N\tguessed groups\ttrue idx\tpredicted |corr|\tsignal/noise']
for s_, gs in (('A', act[:h]), ('B', act[len(act) - h:])):
    xmask = cl.M64
    for m in act:
        if m not in gs: xmask &= ~(15 << (4 * m))
    tidx = sum(k0[m] << (4 * j) for j, m in enumerate(gs)); tag = f'{name}_r{R}{s_}'
    jobs.append(f'{tag} {R} {lg} {rng.randrange(1, 10 ** 9)} {alpha:016x} {xmask:016x} {len(gs)} ' + ' '.join(f'{m} {G[m][1]:x} {G[m][2]:x}' for m in gs)
                + ' ' + ' '.join(f'{khi[i]:016x} {klo[i]:016x}' for i in range(R)))
    info.append(f'{tag}\t{R}\t{lg}\t{",".join(map(str, gs))}\t{tidx:0{len(gs)}x}\t{abs(c):.6e}\t{abs(c) * 2 ** (lg / 2):.1f}')
open(f'{out}/jobs_{name}.txt', 'w', newline='\n').write('\n'.join(jobs) + '\n')
open(f'{out}/jobs_{name}_pred.tsv', 'w', newline='\n').write(f'# K_0 = {K[0]:016x} K_1 = {K[1]:016x} (key schedule with round constants 0), {free} free bits\n' + '\n'.join(info) + '\n')
print('\n'.join(info))
