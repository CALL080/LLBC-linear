# キットの線形 CVC（＋cvcmod.py / add.py が足した条件）を、そのまま CNF に訳す試作。
#
# 方針: STP と「同じ問題」を解くこと。CVC を構文解析して、制約を1本ずつ CNF に置き換える。
#   - XOR・スライス・連結・定数との等号 … ビットごとの節（XOR は Tseitin）
#   - LAT 配列の読み出し（lat[入力 @ 出力] ≠ 0、重みへの含意）… S-box 1個を 10 変数（入力4・出力4・a・h）の
#     許される点の集合として持ち、禁止点を Quine–McCluskey で最小化した節で書く。
#     a = 重み ≥ 2（活性）、h = 重み 4。S-box の重み = 2a + 2h。
#   - 重みの和（BVPLUS）と比較（BVLE）… 段ごとの葉を持つトータライザ（単項の計数器）。段の和・窓の和・全体の和で部品を共有する。
#     STP の BV 加算器の代わりで、Sun らが逐次カウンタで Matsui の条件を入れたのと同じ考え方。
#   - それ以外（OR・IF・NOT など）は Tseitin。
# 解けたら、宣言された変数の値を STP の反例と同じ形（ASSERT( name = 0hex... );）で書き出す。既存の verify.py でそのまま検算できる。
#
# 使い方: python3 cvc2cnf.py in.cvc out.cnf [--map out.map] [--matsui 0,12,24,52,72]
#         python3 cvc2cnf.py --decode out.map solver.out > model.txt
#   --win a-b:lo:hi,...: 第a〜b段の重みの和を [lo, hi] に限る（場合分け用）。na-b:lo:hi は第a〜b段の活性 S-box 数（10-20 追加）
#   --matsui B1,B2,...: r 段の確定最小重み（B_r）。全ての窓 [i..j] に「和 ≥ B_len」と「和 ≤ W − B_前 − B_後」を足す（含意なので解を失わない）
import re, sys, json, itertools

# ---------------------------------------------------------------- 字句・構文
TOK = re.compile(r"\s*(?:(0hex[0-9A-Fa-f]+|0bin[01]+)|([A-Za-z_][A-Za-z0-9_]*)|(\d+)|(=>|[()\[\]:,@=]))")
KW = {'NOT', 'OR', 'AND', 'IF', 'THEN', 'ELSE', 'ENDIF', 'TRUE', 'FALSE', 'BVXOR', 'BVPLUS', 'BVLE', 'BVGE', 'BVLT', 'BVGT'}

def tokenize(s):
    out, i = [], 0
    while i < len(s):
        m = TOK.match(s, i)
        if not m:
            if s[i:].strip() == '': break
            raise SyntaxError(f'字句: {s[i:i+40]!r}')
        i = m.end()
        c, idn, num, sym = m.groups()
        if c: out.append(('const', c))
        elif idn: out.append(('kw', idn) if idn in KW else ('id', idn))
        elif num: out.append(('num', int(num)))
        elif sym: out.append(('sym', sym))
    return out

class P:
    def __init__(s, toks): s.t, s.i = toks, 0
    def peek(s, k=0): return s.t[s.i + k] if s.i + k < len(s.t) else (None, None)
    def eat(s, v=None):
        t = s.t[s.i]
        if v is not None and t[1] != v: raise SyntaxError(f'{v} が要る: {t} @ {s.i}')
        s.i += 1; return t
    def formula(s):
        a = s.orf()
        if s.peek()[1] == '=>': s.eat(); return ('imp', a, s.formula())
        return a
    def orf(s):
        xs = [s.andf()]
        while s.peek()[1] == 'OR': s.eat(); xs.append(s.andf())
        return xs[0] if len(xs) == 1 else ('or', xs)
    def andf(s):
        xs = [s.unary()]
        while s.peek()[1] == 'AND': s.eat(); xs.append(s.unary())
        return xs[0] if len(xs) == 1 else ('and', xs)
    def unary(s):
        if s.peek()[1] == 'NOT': s.eat(); return ('not', s.unary())
        a = s.term()
        if s.peek()[1] == '=': s.eat(); return ('eq', a, s.term())
        return a
    def term(s):
        xs = [s.atom()]
        while s.peek()[1] == '@': s.eat(); xs.append(s.atom())
        return xs[0] if len(xs) == 1 else ('cat', xs)
    def atom(s):
        a = s.primary()
        while s.peek()[1] == '[':
            s.eat('[')
            if s.peek()[0] == 'num' and s.peek(1)[1] == ':':
                hi = s.eat()[1]; s.eat(':'); lo = s.eat()[1]; s.eat(']'); a = ('ext', a, hi, lo)
            else:
                ix = s.term(); s.eat(']'); a = ('read', a, ix)
        return a
    def primary(s):
        k, v = s.peek()
        if v == '(':
            s.eat(); a = s.formula(); s.eat(')'); return a
        if k == 'const': s.eat(); return ('const', v)
        if k == 'id': s.eat(); return ('id', v)
        if v in ('TRUE', 'FALSE'): s.eat(); return ('bool', v == 'TRUE')
        if v == 'IF':
            s.eat(); c = s.formula(); s.eat('THEN'); a = s.term(); s.eat('ELSE'); b = s.term(); s.eat('ENDIF')
            return ('ite', c, a, b)
        if v in ('BVXOR', 'BVPLUS', 'BVLE', 'BVGE', 'BVLT', 'BVGT'):
            s.eat(); s.eat('('); args = []
            if v == 'BVPLUS': args.append(s.eat()[1]); s.eat(',')
            args.append(s.formula())
            while s.peek()[1] == ',': s.eat(); args.append(s.formula())
            s.eat(')'); return (v.lower(), args)
        raise SyntaxError(f'予期しない字句 {k} {v} @ {s.i}')

def parse(s):
    p = P(tokenize(s)); a = p.formula()
    if p.i != len(p.t): raise SyntaxError(f'余り: {p.t[p.i:p.i+5]}')
    return a

def statements(text):
    text = re.sub(r'%[^\n]*', '', text)
    for st in text.split(';'):
        st = ' '.join(st.split())
        if st: yield st

def const_bits(c):
    if c.startswith('0hex'): n, w = int(c[4:], 16), 4 * len(c[4:])
    else: n, w = int(c[4:], 2), len(c[4:])
    return [bool((n >> i) & 1) for i in range(w)]

# ---------------------------------------------------------------- CNF の器
class CNF:
    def __init__(s): s.n, s.cl, s.xs = 0, [], []
    def new(s): s.n += 1; return s.n
    def add(s, c):
        out = []
        for l in c:
            if l is True: return
            if l is False: continue
            out.append(l)
        if not out: raise ValueError('空節（自明に矛盾）')
        s.cl.append(out)
neg = lambda l: (not l) if isinstance(l, bool) else -l

class Sum:                       # Σ coef·lit（lit は葉の段番号つき）
    def __init__(s, terms, const=0): s.terms, s.const = terms, const   # terms: [(lit, coef, group)]

class WeightVar:                 # S-box の重み = 2a + 2h
    def __init__(s, a, h, grp): s.a, s.h, s.grp = a, h, grp

# ---------------------------------------------------------------- S-box: 禁止点の最小化（Quine–McCluskey ＋ 貪欲被覆）
def qm_cnf(nv, allowed):
    off = [m for m in range(1 << nv) if m not in allowed]
    # 素項の生成（off 集合の上の積項 = 禁止する立方体）。立方体は (値, マスク: 1 = 自由)
    cur = {(m, 0) for m in off}; primes = set()
    while cur:
        nxt, used = set(), set()
        bym = {}
        for v, m in cur: bym.setdefault(m, []).append(v)
        for m, vs in bym.items():
            vset = set(vs)
            for v in vs:
                for b in range(nv):
                    bit = 1 << b
                    if m & bit or v & bit: continue
                    if v | bit in vset:
                        nxt.add((v, m | bit)); used.add((v, m)); used.add((v | bit, m))
        primes |= cur - used; cur = nxt
    # 貪欲被覆
    offset = set(off); cover = []
    def pts(c):
        v, m = c; free = [b for b in range(nv) if m >> b & 1]
        for k in range(1 << len(free)):
            x = v
            for i, b in enumerate(free):
                if k >> i & 1: x |= 1 << b
            yield x
    pl = [(c, set(pts(c))) for c in primes]
    left = set(offset)
    while left:
        c, ps = max(pl, key=lambda t: len(t[1] & left))
        cover.append(c); left -= ps
    return cover   # 各立方体 (v, m): 自由でないビット b が v の値をとる点を禁止 → 節 OR(bit_b ≠ v_b)

# ---------------------------------------------------------------- 本体
class Translator:
    def __init__(s, text):
        s.f = CNF(); s.decl = {}; s.bits = {}; s.sym = {}; s.arrays = {}
        s.sboxes = []          # (table, idx_ast, wname)
        s.wmap = {}            # table -> {mag: weight}
        s.tot = {}             # トータライザのキャッシュ
        s.cap = None
        s.stmts = list(statements(text)); s.xormode = False

    # 変数
    def var_bits(s, name):
        if name not in s.bits:
            w = s.decl[name]
            s.bits[name] = [s.f.new() for _ in range(w)]
        return s.bits[name]

    # 項の評価: Bits（リテラルのリスト, LSB 先頭）/ Sum / WeightVar
    def ev(s, a):
        t = a[0]
        if t == 'const': return const_bits(a[1])
        if t == 'id':
            n = a[1]
            if n in s.sym: return s.sym[n]
            return s.var_bits(n)
        if t == 'ext':
            b = s.ev(a[1]); return b[a[3]:a[2] + 1]
        if t == 'cat':
            out = []
            for x in reversed(a[1]): out += s.ev(x)
            return out
        if t == 'bvxor':
            xs = [s.ev(x) for x in a[1]]
            out = xs[0]
            for y in xs[1:]: out = [s.xor(p, q) for p, q in zip(out, y)]
            return out
        if t == 'ite':
            c = s.lit(a[1]); x, y = s.ev(a[2]), s.ev(a[3])
            return [s.mux(c, p, q) for p, q in zip(x, y)]
        if t == 'bvplus':
            terms, const = [], 0
            for x in a[1][1:]:
                v = s.ev(x)
                if isinstance(v, Sum): terms += v.terms; const += v.const
                elif isinstance(v, WeightVar): terms += [(v.a, 2, v.grp), (v.h, 2, v.grp)]
                else:
                    for i, l in enumerate(v):
                        if l is True: const += 1 << i
                        elif l is not False: terms.append((l, 1 << i, None))
            return Sum(terms, const)
        raise ValueError(f'項として評価できない: {t}')

    def xor(s, p, q):
        if isinstance(p, bool): return neg(q) if p else q
        if isinstance(q, bool): return neg(p) if q else p
        r = s.f.new()
        if s.xormode: s.f.xs.append([-r, p, q]); return r       # r ⊕ p ⊕ q = 0 ⇔ (¬r) ⊕ p ⊕ q = 1
        for c in ([-r, p, q], [-r, -p, -q], [r, -p, q], [r, p, -q]): s.f.add(c)
        return r
    def mux(s, c, p, q):
        if isinstance(c, bool): return p if c else q
        if p is True and q is False: return c
        if p is False and q is True: return neg(c)
        if p == q: return p
        r = s.f.new()
        for cl in ([neg(c), neg(p), r], [neg(c), p, -r], [c, neg(q), r], [c, q, -r]): s.f.add(cl)
        return r
    def and_(s, ls):
        ls = [l for l in ls if l is not True]
        if any(l is False for l in ls): return False
        if not ls: return True
        if len(ls) == 1: return ls[0]
        r = s.f.new()
        for l in ls: s.f.add([-r, l])
        s.f.add([r] + [neg(l) for l in ls]); return r
    def or_(s, ls): return neg(s.and_([neg(l) for l in ls]))

    # 式 → リテラル（Tseitin）
    def lit(s, a):
        t = a[0]
        if t == 'bool': return a[1]
        if t == 'not': return neg(s.lit(a[1]))
        if t == 'and': return s.and_([s.lit(x) for x in a[1]])
        if t == 'or': return s.or_([s.lit(x) for x in a[1]])
        if t == 'imp': return s.or_([neg(s.lit(a[1])), s.lit(a[2])])
        if t == 'eq': return s.eq_lit(a[1], a[2])
        if t in ('bvle', 'bvge', 'bvlt', 'bvgt'): raise ValueError('比較は最上位の ASSERT でだけ扱う')
        raise ValueError(f'式として評価できない: {t}')

    def eq_lit(s, x, y):
        X, Y = s.ev(x), s.ev(y)
        if isinstance(X, WeightVar) or isinstance(Y, WeightVar):
            W, c = (X, Y) if isinstance(X, WeightVar) else (Y, X)
            v = sum(1 << i for i, b in enumerate(c) if b is True)
            return {0: neg(W.a), 2: s.and_([W.a, neg(W.h)]), 4: W.h}.get(v, False)
        return s.and_([neg(s.xor(p, q)) for p, q in zip(X, Y)])

    # 最上位の ASSERT
    def assert_(s, a):
        t = a[0]
        if t == 'eq':
            x, y = a[1], a[2]
            if x[0] == 'id' and x[1] in s.decl and x[1] not in s.bits and x[1] not in s.sym and y[0] == 'bvplus':
                s.sym[x[1]] = s.ev(y); return              # total_weight / rw_k の定義
            X, Y = s.ev(x), s.ev(y)
            if isinstance(X, (Sum, WeightVar)) or isinstance(Y, (Sum, WeightVar)):
                s.f.add([s.eq_lit(x, y)]); return
            for p, q in zip(X, Y):
                if isinstance(p, bool) and isinstance(q, bool):
                    if p != q: raise ValueError('定数どうしの矛盾')
                elif isinstance(p, bool): s.f.add([q if p else -q])
                elif isinstance(q, bool): s.f.add([p if q else -p])
                else: s.f.add([-p, q]); s.f.add([p, -q])
            return
        if t == 'not' and a[1][0] == 'eq':
            X, Y = s.ev(a[1][1]), s.ev(a[1][2])
            if not (isinstance(X, list) and isinstance(Y, list)): s.f.add([s.lit(a)]); return
            s.f.add([s.xor(p, q) for p, q in zip(X, Y)]); return
        if t == 'or': s.f.add([s.lit(x) for x in a[1]]); return
        if t == 'and':
            for x in a[1]: s.assert_(x)
            return
        if t == 'imp': s.f.add([neg(s.lit(a[1])), s.lit(a[2])]); return
        if t in ('bvle', 'bvge', 'bvlt', 'bvgt'):
            x, y = a[1]
            if t in ('bvge', 'bvgt'): x, y = y, x
            strict = t in ('bvlt', 'bvgt')
            s.cmp(s.ev(x), s.ev(y), strict); return
        s.f.add([s.lit(a)])

    # ---------------- 計数器
    def as_sum(s, v):
        if isinstance(v, Sum): return v
        if isinstance(v, WeightVar): return Sum([(v.a, 2, v.grp), (v.h, 2, v.grp)])
        c = sum(1 << i for i, b in enumerate(v) if b is True)
        if all(isinstance(b, bool) for b in v): return Sum([], c)
        return Sum([(l, 1 << i, None) for i, l in enumerate(v) if not isinstance(l, bool)], c)

    def unary(s, S):
        """Σ lit（係数をそろえたもの）の単項表現 u[j] ⇔ 和 ≥ j（j=1..cap）。返り値 (u, coef)。"""
        coefs = {c for _, c, _ in S.terms}
        if len(coefs) > 1: raise ValueError(f'係数がそろわない和: {coefs}')
        coef = coefs.pop() if coefs else 1
        groups = {}
        for l, _, g in S.terms: groups.setdefault(g, []).append(l)
        keys = sorted(groups, key=lambda g: (g is None, g if g is not None else 0))
        # 重み（係数2）の和は全体の上限 W/2 を超えられないので W/2+1 で打ち切る。活性数などは打ち切らない
        cap = s.cap if (coef == 2 and s.cap) else 10 ** 9
        leaves = [s.tot_leaf(tuple(groups[g]), cap) for g in keys]
        return s.merge_tree(leaves, cap), coef

    def tot_leaf(s, lits, cap):
        key = ('leaf', lits, cap)
        if key not in s.tot:
            s.tot[key] = s.build(list(lits), cap)
        return s.tot[key]

    def build(s, lits, cap):
        if len(lits) == 1: return [lits[0]]
        m = len(lits) // 2
        return s.merge(s.build(lits[:m], cap), s.build(lits[m:], cap), cap)

    def merge_tree(s, us, cap):
        if len(us) == 1: return us[0]
        key = ('tree', tuple(tuple(u) for u in us), cap)
        if key in s.tot: return s.tot[key]
        m = len(us) // 2
        r = s.merge(s.merge_tree(us[:m], cap), s.merge_tree(us[m:], cap), cap)
        s.tot[key] = r; return r

    def merge(s, A, B, cap):
        key = ('m', tuple(A), tuple(B), cap)
        if key in s.tot: return s.tot[key]
        cap = min(len(A) + len(B), cap)
        R = [s.f.new() for _ in range(cap)]
        a = [True] + A + [False]; b = [True] + B + [False]   # a[i] ⇔ ≥ i
        for i in range(len(A) + 1):
            for j in range(len(B) + 1):
                k = min(i + j, cap)
                if k >= 1: s.f.add([neg(a[i]), neg(b[j]), R[k - 1]])                    # ≥i かつ ≥j → ≥ i+j
                if i + j + 1 <= cap: s.f.add([a[i + 1], b[j + 1], -R[i + j]])            # <i+1 かつ <j+1 → < i+j+1
        s.tot[key] = R; return R

    def ge(s, S, k):        # 和 ≥ k のリテラル
        u, c = s.unary(S); k = -(-(k - S.const) // c)
        if k <= 0: return True
        if k > len(u): return False
        return u[k - 1]

    def cmp(s, X, Y, strict):
        X, Y = s.as_sum(X), s.as_sum(Y)
        if not X.terms and not Y.terms:
            if not (X.const < Y.const if strict else X.const <= Y.const): raise ValueError('定数比較が偽')
            return
        if not Y.terms:          # X ≤ c
            c = Y.const - (1 if strict else 0)
            s.f.add([neg(s.ge(X, c + 1))]); return
        if not X.terms:          # c ≤ Y
            c = X.const + (1 if strict else 0)
            s.f.add([s.ge(Y, c)]); return
        # 和 ≤ 和: 単項どうしで A≥j → B≥j（係数・定数がそろう場合のみ）
        ua, ca = s.unary(X); ub, cb = s.unary(Y)
        if ca != cb or X.const or Y.const or strict: raise ValueError('和どうしの比較はそろった形だけ')
        for j in range(len(ua)):
            s.f.add([-ua[j], ub[j]] if j < len(ub) else [-ua[j]])

    # ---------------- 全体
    def win(s, i, j):           # 第 i〜j 段の重みの和
        return Sum([t for w in s.sym.values() if isinstance(w, WeightVar) and i <= w.grp <= j
                    for t in ((w.a, 2, w.grp), (w.h, 2, w.grp))])

    def act(s, i, j):           # 第 i〜j 段の活性 S-box 数（a = 重み ≥ 2 ⇔ 入出力マスクが非0）
        return Sum([(w.a, 1, w.grp) for w in s.sym.values() if isinstance(w, WeightVar) and i <= w.grp <= j])

    def run(s, matsui=None, wins=()):
        asts = []
        for st in s.stmts:
            m = re.fullmatch(r'(\w+) *: *BITVECTOR\((\d+)\)', st)
            if m: s.decl[m.group(1)] = int(m.group(2)); continue
            m = re.fullmatch(r'(\w+) *: *ARRAY BITVECTOR\((\d+)\) OF BITVECTOR\((\d+)\)', st)
            if m: s.arrays[m.group(1)] = {}; continue
            if st.startswith(('QUERY', 'COUNTEREXAMPLE')): continue
            m = re.fullmatch(r'ASSERT\((.*)\)', st)
            if not m: raise SyntaxError(f'文: {st[:80]}')
            body = m.group(1)
            m2 = re.fullmatch(r'\((\w+)\[0hex([0-9a-f]+)\] = 0hex([0-9a-f]+)\)', body)
            if m2 and m2.group(1) in s.arrays:
                s.arrays[m2.group(1)][int(m2.group(2), 16)] = int(m2.group(3), 16); continue
            m2 = re.fullmatch(r'NOT\(\((\w+)\[(.*)\] = 0hex0+\)\)', body)
            if m2 and m2.group(1) in s.arrays:
                s.sboxes.append([m2.group(1), parse(m2.group(2)), None]); continue
            m2 = re.fullmatch(r'\(\((\w+)\[(.*)\] = 0hex([0-9a-f]+)\) => \((\w+) = 0hex([0-9a-f]+)\)\)', body)
            if m2 and m2.group(1) in s.arrays:
                tb, mag, wn, wv = m2.group(1), int(m2.group(3), 16), m2.group(4), int(m2.group(5), 16)
                s.wmap.setdefault(tb, {})[mag] = wv
                if s.sboxes[-1][2] is None: s.sboxes[-1][2] = wn
                elif s.sboxes[-1][2] != wn: raise ValueError('S-box と重みの対応が崩れた')
                continue
            asts.append(parse(body))
        # 全体の上限（計数器の上限に使う）
        for a in asts:
            if a[0] == 'bvle' and a[1][0] == ('id', 'total_weight') and a[1][1][0] == 'const':
                W = int(a[1][1][1][4:], 16); s.W = W; s.cap = W // 2 + 1
        # S-box
        cubes = {}
        s.sbox_info = []
        for tb, ix, wn in s.sboxes:
            if tb not in cubes:
                allowed = set()
                for idx, mag in s.arrays[tb].items():
                    if mag == 0: continue
                    w = s.wmap[tb][mag]
                    if w not in (0, 2, 4): raise ValueError(f'重み {w} は未対応')
                    allowed.add(idx | (int(w >= 2) << 8) | (int(w == 4) << 9))
                cubes[tb] = qm_cnf(10, allowed)
            xb = s.ev(ix)                     # 8 ビット: [出力0..3, 入力0..3]（LSB 先頭）
            m = re.fullmatch(r'w_sbox_layer_(\d+)_s(\d+)', wn)
            grp = (int(m.group(1)) - 5) // 23 + 1 if m else None      # 段番号（LLBC キットの番号づけ）
            a_, h_ = s.f.new(), s.f.new()
            vs = xb + [a_, h_]
            for v, msk in cubes[tb]:
                s.f.add([(neg(vs[b]) if v >> b & 1 else vs[b]) for b in range(10) if not msk >> b & 1])
            s.sym[wn] = WeightVar(a_, h_, grp)
            s.sbox_info.append((wn, a_, h_))
        s.ncub = {tb: len(c) for tb, c in cubes.items()}
        for a in asts: s.assert_(a)
        # Matsui の窓の条件
        if matsui:
            rounds = sorted({w.grp for w in s.sym.values() if isinstance(w, WeightVar)})
            R = len(rounds); B = [0] + list(matsui)      # B[r] = r 段の最小
            win = s.win
            for i in range(1, R + 1):
                for j in range(i, R + 1):
                    L = j - i + 1
                    if L == R: continue
                    if L < len(B) and B[L] > 0: s.f.add([s.ge(win(i, j), B[L])])
                    rest = (B[i - 1] if i - 1 < len(B) else None, B[R - j] if R - j < len(B) else None)
                    if None not in rest and sum(rest) > 0:
                        ub = s.W - sum(rest)
                        if ub < 0: raise ValueError('窓の上限が負')
                        s.f.add([neg(s.ge(win(i, j), ub + 1))])
        # 場合分け: 窓の和を範囲に固定（--win a-b:lo:hi は重みの和、na-b:lo:hi は活性 S-box 数）
        for kind, i, j, lo, hi in wins:
            S = s.win(i, j) if kind == 'w' else s.act(i, j)
            s.f.add([s.ge(S, lo)]); s.f.add([neg(s.ge(S, hi + 1))])
        return s

    def write(s, path, mappath):
        with open(path, 'w') as o:
            o.write(f'p cnf {s.f.n} {len(s.f.cl)}\n')
            o.write('\n'.join(' '.join(map(str, c)) + ' 0' for c in s.f.cl)); o.write('\n')
        json.dump({'bits': s.bits, 'decl': s.decl,
                   'w': {wn: [a, h] for wn, a, h in s.sbox_info}}, open(mappath, 'w'))

def decode(mappath, outpath):
    mp = json.load(open(mappath)); val = set()
    st = None
    for line in open(outpath):
        if line.startswith('s '): st = line.split(None, 1)[1].strip()
        if line.startswith('v '):
            val |= {int(x) for x in line.split()[1:] if int(x) > 0}
    print(f'% solver: {st}')
    if st != 'SATISFIABLE': return
    for n, bs in mp['bits'].items():
        v = sum(1 << i for i, l in enumerate(bs) if l in val)
        w = len(bs)
        print(f'ASSERT( {n} = 0hex{v:0{(w + 3) // 4}x} );')
    tot = 0
    for n, (a, h) in mp['w'].items():
        w = 2 * (a in val) + 2 * (h in val); tot += w
        print(f'ASSERT( {n} = 0hex{w:04x} );')
    print(f'ASSERT( total_weight = 0hex{tot:04x} );')

if __name__ == '__main__':
    ar = sys.argv[1:]
    if ar[0] == '--decode': decode(ar[1], ar[2]); sys.exit()
    src, dst = ar[0], ar[1]
    mp = ar[ar.index('--map') + 1] if '--map' in ar else dst + '.map'
    mt = [int(x) for x in ar[ar.index('--matsui') + 1].split(',')] if '--matsui' in ar else None
    wins = []
    if '--win' in ar:      # 例: --win 1-3:48:48,4-6:48:54   場合分け用（全場合を覆うかは呼ぶ側の責任）
        for x in ar[ar.index('--win') + 1].split(','):
            ab, lo, hi = x.split(':'); kind = 'n' if ab[0] == 'n' else 'w'; a, b = ab.lstrip('n').split('-')
            wins.append((kind, int(a), int(b), int(lo), int(hi)))
    T = Translator(open(src, encoding='utf8').read())
    if '--xor' in ar: sys.exit('--xor は検査で誤り（2段 ≤10 の解なしが解ありになった、10-19）。直すまで使わない')
    T.xormode = False
    T.run(mt, wins)
    T.write(dst, mp)
    print(f'vars {T.f.n} clauses {len(T.f.cl)} sbox {len(T.sbox_info)} cubes {T.ncub} cap {T.cap}', file=sys.stderr)
