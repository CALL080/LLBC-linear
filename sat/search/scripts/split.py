# 適応分割の規則（純粋な関数だけ。adapt.py と試験から使う）。
#
# 1本（piece）= 根の問い合わせ（型 × 回転の CVC）＋ 窓の条件 {鍵: (lo, hi)} の組。鍵は2種類:
#   (a, b)       第a〜b段の重みの和 ∈ [lo, hi]          （cvc2cnf.py --win a-b:lo:hi）
#   (k, k, 'n')  第k段の活性 S-box 数 ∈ [lo, hi]         （cvc2cnf.py --win nk-k:lo:hi）
# 時間切れの本は、鍵を1つ選んでその範囲を連続した区間に分け、子の本にする。
#
# 全場合を覆う理由（鍵の選び方・区間の置き方の良し悪しと無関係に成り立つ）:
#   子 i の条件 = 親の条件 ∧ (lo_i ≤ 値 ≤ hi_i)。区間は親の範囲 [plo, phi]（条件なしなら full_range: 重みは [0, W]、
#   活性数は [0, 32×段数]）を、すき間・重なりなく整数で分ける（lo_1 = plo、lo_{i+1} = hi_i + 1、hi_last = phi）。
#   値はいつもこの範囲に入る（重みは非負で全体 ≤ W、活性 S-box は1段32個）ので、親の解はちょうど1つの子の解。
#   partition() の assert と adapt.py check（journal だけから、標本でも）で確かめる。
# 区間の置き方（速さだけに効く）:
#   値の取りうる範囲を型の下界（typelb）で見積もり、その中の値（重みは偶数、活性数は整数）を分ける。
#   見積もりの外は両端の区間に吸収する（両端は Matsui の窓の条件などですぐ解なしになる）。
#   6段の実測で重さは小さい側〜中ほどに集中したので、既定は小さい側を細かく（幅の比 1:1:2:4…、geo）。
# 鍵の順: 活性段を二分した窓（前半・後半・その半分…単独の段まで）の重みの和、そのあと段ごとの活性 S-box 数。
#   活性数は 4段の試し（型 0110 で段の重みを1つの値に固定しても 466 秒の本）で、活性数で分けると最長 169 秒・合計 305 秒（10-20）。
import typelb


def windows_for(s):
    """型 s の鍵の列。活性段を二分していく窓（全体は除く）の重みの和、そのあと段ごとの活性 S-box 数。"""
    act = [k for k in range(1, len(s) + 1) if s[k - 1] == '1']
    out, q = [], [(0, len(act) - 1)]
    while q:
        i, j = q.pop(0)
        if (i, j) != (0, len(act) - 1): out.append((act[i], act[j]))
        if i < j:
            m = (i + j + 1) // 2
            q += [(i, m - 1), (m, j)]
    return out + [(k, k, 'n') for k in act]


def full_range(key, W):
    return (0, 32 * (key[1] - key[0] + 1)) if len(key) == 3 else (0, W)


def estimate(s, W, lb, wins, key):
    """鍵の値の取りうる範囲の見積もり（区間の置き方にだけ使う。正しさには関係しない）。"""
    if len(key) == 3:                              # 活性数: 段の重み w について 2n ≤ w ≤ 4n、活性段なので n ≥ 1
        k = key[0]; wlo, whi = wins.get((k, k), (12, W))
        lo, hi = max(1, -(-wlo // 4)), min(32, whi // 2)
        if key in wins: lo, hi = max(lo, wins[key][0]), min(hi, wins[key][1])
        return lo, hi
    a, b = key; R = len(s)
    wk = {w: v for w, v in wins.items() if len(w) == 2}
    # 隣の非活性段（重み0）を含めた部分型で下界を取る（例: 0110110 の第2〜3段は '0110' として ≥52）
    xa = a - 1 if a > 1 and s[a - 2] == '0' else a
    xb = b + 1 if b < R and s[b] == '0' else b
    lo = lb(s[xa - 1:xb])
    hi = W - lb(s[:a - 1]) - lb(s[b:])
    inside = [w for w in wk if a <= w[0] and w[1] <= b and w != key]
    outside = [w for w in wk if w[1] < a or w[0] > b]
    around = [w for w in wk if w[0] <= a and b <= w[1] and w != key]
    def maximal(ws):
        return [w for w in ws if not any(v != w and v[0] <= w[0] and w[1] <= v[1] for v in ws)]
    lo = max(lo, sum(wk[w][0] for w in maximal(inside)))
    hi = min(hi, W - sum(wk[w][0] for w in maximal(outside)))
    for v in around:                              # 外側の窓の上限 − 残りの部分の下界
        hi = min(hi, wk[v][1] - lb(s[v[0] - 1:a - 1]) - lb(s[b:v[1]]))
    if key in wk: lo, hi = max(lo, wk[key][0]), min(hi, wk[key][1])
    return lo, hi


def values(key, lo, hi):
    if len(key) == 3: return list(range(lo, hi + 1))
    lo += lo & 1
    return list(range(lo, hi + 1, 2))             # 重みは偶数（S-box の重みが 0/2/4）


def bin_sizes(n, k, shape):
    """n 個の値を k 個に。geo: 小さい側を細かく（比 1:1:2:4…）、even: 均等。各 ≥1。"""
    k = min(k, n)
    if shape == 'even':
        q, r = divmod(n, k); return [q + (1 if i < r else 0) for i in range(k)]
    ratio = [1] + [2 ** i for i in range(k - 1)]
    sz = [max(1, round(n * x / sum(ratio))) for x in ratio]
    while sum(sz) > n:
        i = max(range(k), key=lambda t: (sz[t], t)); sz[i] -= 1
    while sum(sz) < n: sz[-1] += 1
    assert sum(sz) == n and min(sz) >= 1
    return sz


def partition(plo, phi, vals, sizes):
    """値 vals を sizes 個ずつ区間にまとめ、両端を [plo, phi] まで伸ばす。すき間・重なりが無いことを確かめる。"""
    cuts, i = [], 0
    for z in sizes:
        cuts.append((vals[i], vals[i + z - 1])); i += z
    rng = []
    for t, (x, y) in enumerate(cuts):
        lo = plo if t == 0 else rng[-1][1] + 1
        hi = phi if t == len(cuts) - 1 else y
        rng.append((lo, hi))
    assert rng[0][0] == plo and rng[-1][1] == phi
    for (x, y), (u, v) in zip(rng, rng[1:]): assert u == y + 1
    assert all(x <= y for x, y in rng), rng
    return rng


def choose(s, W, B, wins, nb=4, shape='geo', known=None):
    """時間切れの本 (型 s, 条件 wins) の分け方。返り値 (鍵, [(lo, hi), ...]) か、分けられなければ None。
    鍵の選び方: まだ条件の無い鍵を列の順に。全部に条件があれば、見積もりの中で値が最も多く残っている鍵。"""
    lb = typelb.make_lb(B, typelb.KNOWN if known is None else known)
    cand = []
    for w in windows_for(s):
        plo, phi = wins.get(w, full_range(w, W))
        elo, ehi = estimate(s, W, lb, wins, w)
        vals = values(w, max(plo, elo), min(phi, ehi))
        if len(vals) >= 2: cand.append((w, plo, phi, vals))
    if not cand: return None
    fresh = [c for c in cand if c[0] not in wins]
    w, plo, phi, vals = fresh[0] if fresh else max(cand, key=lambda c: len(c[3]))
    return w, partition(plo, phi, vals, bin_sizes(len(vals), nb, shape))


def keystr(k): return (f'n{k[0]}-{k[1]}' if len(k) == 3 else f'{k[0]}-{k[1]}')


def parsekey(t):
    n = t.startswith('n'); a, b = t.lstrip('n').split('-')
    return (int(a), int(b), 'n') if n else (int(a), int(b))


def fmt(wins):
    return ','.join(f'{keystr(k)}:{lo}:{hi}' for k, (lo, hi) in sorted(wins.items())) or '-'


def parse(t):
    if t in ('-', ''): return {}
    out = {}
    for x in t.split(','):
        k, lo, hi = x.split(':'); out[parsekey(k)] = (int(lo), int(hi))
    return out


def value(key, wt, na):
    """段ごとの重み wt・活性数 na（dict）から鍵の値（検査用）"""
    d = na if len(key) == 3 else wt
    return sum(d.get(k, 0) for k in range(key[0], key[1] + 1))


if __name__ == '__main__':
    # 自己点検: 型ごとの鍵の列と、続けて分けたときの分け方を表示する
    B = typelb.B_CONFIRMED + [typelb.B6_PROVISIONAL]
    for s, W in (('0110110', 106), ('0111110', 106), ('01111101', 126), ('11111111', 138)):
        print(s, W, ' '.join(map(keystr, windows_for(s))))
        wins = {}
        for d in range(6):
            c = choose(s, W, B, wins)
            if not c: break
            w, rng = c; print('   ', keystr(w), rng)
            wins[w] = rng[0]
        assert parse(fmt(wins)) == wins
