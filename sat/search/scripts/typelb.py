# 型（γ_k の 0/非0 の並び）ごとの重みの下界。r6lb.py（6段用）を任意の段数に一般化したもの。
#
# 下界の作り方（どれも「部分の確定値を足す」だけ。解を失う推論は入れない）:
#   * 部分型の確定値 KNOWN（研究室・自宅で確定した、型を固定したときの最小）と、段数ごとの確定最小 B_r
#   * 区切り: 連続する2つの部分に分けて下界を足す（部分の特性はそれ自体が短い段数の特性）
#   * 非活性段での重ね合わせ: 非活性段 k（重み0）を両方に含めて分ける
# B は「r 段の最小」の列 B[1], B[2], ...（B[1] = 0）。確定していない値は渡さないこと（下界が正しくなくなる）。
# 6段の B6 = 104 は 2026-10-20 時点で研究室の確認待ち（暫定）。これを使った 7段・8段の除外も暫定になる。
import itertools

KNOWN = {'1': 12, '0': 0, '11': 24, '10': 12, '01': 12,
         '010': 36, '011': 36, '110': 36, '111': 48, '101': 24,
         '1010': 54, '0101': 54, '1111': 52, '0110': 52,
         '01110': 72, '01010': 72}
B_CONFIRMED = [0, 12, 24, 52, 72]          # B1..B5（確定）
B6_PROVISIONAL = 104                       # 6段（研究室で ≤102 解なしを確認中）


def make_lb(B, known=KNOWN):
    """B = [B1, B2, ...] から型の下界関数 lb(s) を作る。"""
    m = {r: b for r, b in enumerate(B, 1)}
    memo = {}

    def seg(s):
        if set(s) == {'0'}: return 0
        return max(known.get(s, 0), m.get(len(s), 0))

    def lb(s):
        if s == '': return 0
        if s in memo: return memo[s]
        if '00' in s: raise ValueError(f'型 {s} は 00 を含む（自明解だけ）')
        best = seg(s)
        for k in range(1, len(s)):                 # 区切り
            best = max(best, lb(s[:k]) + lb(s[k:]))
        for k in range(1, len(s) - 1):             # 非活性段で重ねる
            if s[k] == '0': best = max(best, lb(s[:k + 1]) + lb(s[k:]))
        memo[s] = best
        return best
    return lb


def types(R):
    """00 を含まず、非自明で、逆順の代表（s ≤ 逆順）の型。"""
    out = []
    for p in itertools.product('01', repeat=R):
        s = ''.join(p)
        if '1' not in s or '00' in s or s[::-1] < s: continue
        out.append(s)
    return out


if __name__ == '__main__':
    # 自己点検: 6段で r6lb.py と同じ値になること。7段・8段の型の数え上げを表示
    import sys, os, contextlib, io
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    with contextlib.redirect_stdout(io.StringIO()):
        import r6lb
    lb6 = make_lb(B_CONFIRMED)
    for s in types(6):
        assert lb6(s) == r6lb.lb(s), (s, lb6(s), r6lb.lb(s))
    print('6段: r6lb.py と全型一致')
    B = B_CONFIRMED + [B6_PROVISIONAL]
    for R, W in ((7, 106), (8, 126), (8, 138)):
        lb = make_lb(B); ts = types(R); keep = [s for s in ts if lb(s) <= W]
        print(f'{R}段 ≤{W}: 型 {len(ts)} 中 {len(keep)} 型（B6=104 暫定）: ' + ' '.join(f'{s}:{lb(s)}' for s in keep))
