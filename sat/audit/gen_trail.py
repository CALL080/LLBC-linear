# Independent generator of random LLBC-128 linear trails, built only from the kit's design.json
# (S-box tables, rotation amounts, MixWord graph). Does not import any project code.
#
# Mask rules used (standard linear-trail rules, derived by hand from design.json):
#   round k input (L, R) masks; L forks into F's two branches and into the new R (= L xor K_hi).
#   F: SB(rotl3(L)) and SA(rotl19(L xor K_hi)) -> MixWord(X = SB out (high), Y = SA out (low)) -> xor R xor K_lo -> new L.
#   gamma_k = mask on F output = mask on new L.  Fin_k = rotr19(uA) ^ rotr3(uB) = gamma_{k-1} ^ gamma_{k+1}.
import json, random, sys

M64 = (1 << 64) - 1
def rotl(x, r, w=64): r %= w; return ((x << r) | (x >> (w - r))) & ((1 << w) - 1)
def rotr(x, r, w=64): return rotl(x, w - r, w)
def par(x): return bin(x).count('1') & 1

def load(design_path):
    d = json.load(open(design_path, encoding='utf8'))
    nodes = {n['id']: n for n in d['graph']['nodes']}
    assert nodes['f_sbox']['inputs'] == ['rotate_2'] and nodes['sbox_layer_3']['inputs'] == ['rotate_1']
    SA = nodes['f_sbox']['params']['table']; SB = nodes['sbox_layer_3']['params']['table']
    rA = nodes['rotate_2']['params']; rB = nodes['rotate_1']['params']
    assert rA['direction'] == 'left' and rB['direction'] == 'left'
    assert nodes['rotate_2']['inputs'] == ['f_key'] and nodes['rotate_1']['inputs'] == ['left']
    assert nodes['concat_5']['inputs'] == ['sbox_layer_3', 'f_sbox']          # CONCAT: first input = high word
    assert nodes['joined']['inputs'] == ['xor_7', 'f_key']                     # new L = R ^ F ^ K_lo, new R = L ^ K_hi
    mod = d['graph']['modules'][0]['graph']; mn = {n['id']: n for n in mod['nodes']}
    def mix(inp):                                                              # generic evaluator of the MixWord module
        val = {}
        def ev(i):
            if i in val: return val[i]
            n = mn[i]; op = n['op']; a = [ev(x) for x in n['inputs']]
            if op == 'INPUT': v = inp
            elif op == 'SLICE': v = (a[0] >> n['params']['start']) & ((1 << n['width']) - 1)
            elif op == 'XOR': v = a[0] ^ a[1]
            elif op == 'ROTATE':
                assert n['params']['direction'] == 'left'; v = rotl(a[0], n['params']['amount'], n['width'])
            elif op == 'OUTPUT': v = a[0]
            else: raise ValueError(op)
            val[i] = v; return v
        return ev('output')
    return SA, SB, rA['amount'], rB['amount'], mix

def setup(design_path):
    SA, SB, ra, rb, mix = load(design_path)
    colX = [mix((1 << i) << 64) for i in range(64)]                            # X = high word = SB output
    colY = [mix(1 << i) for i in range(64)]
    def mt(g):  # mask on MixWord output -> masks on (X, Y)
        return sum(par(g & colX[i]) << i for i in range(64)), sum(par(g & colY[i]) << i for i in range(64))
    for _ in range(100):
        g, X, Y = (random.getrandbits(64) for _ in range(3)); a, b = mt(g)
        assert par(g & mix((X << 64) | Y)) == par(a & X) ^ par(b & Y)
    def lat(S, u, v): return sum(1 - 2 * (par(u & x) ^ par(v & S[x])) for x in range(16)) // 2
    W = {}
    for name, S in (('SA', SA), ('SB', SB)):
        for u in range(16):
            for v in range(16):
                c = abs(lat(S, u, v))
                if c: W[name, u, v] = {8: 0, 4: 2, 2: 4}[c]                       # KeyError if |LAT| = 6 (non-integer weight)
    opts = {(name, v): [u for u in range(16) if (name, u, v) in W] for name in ('SA', 'SB') for v in range(16)}
    return dict(mt=mt, W=W, opts=opts, ra=ra, rb=rb)

def nib(x, i): return (x >> 4 * i) & 15

def sbox_side(env, name, v, rnd):
    u, w, act = 0, 0, 0
    for i in range(16):
        vi = nib(v, i)
        ui = rnd.choice(env['opts'][name, vi])
        u |= ui << 4 * i
        w += env['W'][name, ui, vi]; act += 1 if (ui or vi) else 0
    return u, w, act

def random_trail(env, R, rnd, g1_active=None):
    """forward construction: free gamma_0, gamma_1; every round valid by construction. Returns dict or None if some gamma_k = 0."""
    k1 = g1_active if g1_active is not None else rnd.randint(1, 16)
    pos = rnd.sample(range(16), k1)
    g = {0: rnd.getrandbits(64), 1: sum(rnd.randint(1, 15) << 4 * p for p in pos)}
    rounds = []
    for k in range(1, R + 1):
        vB, vA = env['mt'](g[k])
        uA, wA, aA = sbox_side(env, 'SA', vA, rnd)
        uB, wB, aB = sbox_side(env, 'SB', vB, rnd)
        fin = rotr(uA, env['ra']) ^ rotr(uB, env['rb'])
        g[k + 1] = g[k - 1] ^ fin
        rounds.append(dict(uA=uA, vA=vA, uB=uB, vB=vB, w=wA + wB, act=aA + aB))
    if any(g[k] == 0 for k in range(1, R + 1)): return None
    return dict(R=R, g=g, rounds=rounds, total=sum(r['w'] for r in rounds))

def check(env, t):
    """independent re-check of a trail (also used after reversing / rotating)"""
    R, g = t['R'], t['g']; tot = 0
    for k in range(1, R + 1):
        r = t['rounds'][k - 1]
        assert env['mt'](g[k]) == (r['vB'], r['vA'])
        assert rotr(r['uA'], env['ra']) ^ rotr(r['uB'], env['rb']) == g[k - 1] ^ g[k + 1]
        w = sum(env['W'][n, nib(u, i), nib(v, i)] for n, u, v in (('SA', r['uA'], r['vA']), ('SB', r['uB'], r['vB'])) for i in range(16))
        assert w == r['w']; tot += w
    assert tot == t['total']

def reverse(t):
    R = t['R']
    return dict(R=R, g={k: t['g'][R + 1 - k] for k in range(R + 2)}, rounds=list(reversed(t['rounds'])), total=t['total'])

def rotate(t, r):   # rotate every 64-bit mask left by 4r bits
    f = lambda x: rotl(x, 4 * r)
    return dict(R=t['R'], g={k: f(v) for k, v in t['g'].items()},
                rounds=[{**x, **{n: f(x[n]) for n in ('uA', 'vA', 'uB', 'vB')}} for x in t['rounds']], total=t['total'])

def normal_class(x):
    """(j, r): rotate left by 4r so that the longest cyclic run of zero nibbles (length 15-j) sits at nibbles j+1..15"""
    act = [nib(x, i) != 0 for i in range(16)]
    if all(act): return 15, 0
    best = (-1, 0)
    for s in range(16):                      # run starting at nibble s
        L = 0
        while L < 16 and not act[(s + L) % 16]: L += 1
        if L > best[0]: best = (L, s)
    L, s = best; j = 15 - L
    r = (j + 1 - s) % 16                     # nibble s -> nibble j+1
    y = rotl(x, 4 * r)
    assert all(nib(y, i) == 0 for i in range(j + 1, 16)) and nib(y, 0) and nib(y, j)
    return j, r

if __name__ == '__main__':
    env = setup(sys.argv[1]); rnd = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    R = int(sys.argv[2]); t = None
    while t is None: t = random_trail(env, R, rnd)
    check(env, t); print(t['total'], [r['w'] for r in t['rounds']])
