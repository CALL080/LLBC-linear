# R 段 ≤W の線形特性を「型 × 4bit 回転の正規形」で分けた根の問い合わせ（CVC）を作る。gen6.py を任意の段数に一般化したもの。
#
# 場合分け（すべて「場合分け」か「含意」。解を失う条件は入れない）。規則は gen6.py と同じ:
#   * 型: γ_k の 0/非0。"00" を含む型は自明解だけ。逆順の型は同じ最小を持つので片方だけ（逆向きの対称性）
#   * 型の下界（typelb.py）が W を超える型は除外（--all-types で除外しない。試験用）
#   * 4bit 回転: 最初の活性段の γ を正規形 w<k>:<j>（j=0..15）に。16本で全体を覆う
#   * 回文の型は外側の活性段どうしで rw_a ≤ rw_b（逆向きの対称性）
# 含意（冗長な条件）:
#   * 段の重み: 活性段 ≥ 12、両隣が内側で非活性なら ≥ 36（打ち消し段）。上限は W − 他の段の下限の和
#   * 型の窓の下界: 窓の部分型の確定値（typelb.KNOWN）が B_L を超えるとき W トークン
#   * Matsui の窓（cvc2cnf.py --matsui B1,..）: 実行器（adapt.py）が CNF を作るときに付ける
#
# 使い方（パッケージの最上位で）:
#   python3 scripts/gen78.py <R> <W> <作業フォルダ> [--B 0,12,24,52,72,104] [--types 型,..] [--all-types] [--b6-confirmed]
# 作業フォルダに roots/<名前>.cvc と roots.tsv（名前・型・j・R・W・Matsui の B・解く順）、assumptions.txt を書く。
import argparse, os, sys
here = os.path.dirname(os.path.abspath(__file__)); top = os.path.dirname(here)
sys.path.insert(0, here)
import cvcmod, typelb

ap = argparse.ArgumentParser()
ap.add_argument('R', type=int); ap.add_argument('W', type=int); ap.add_argument('out')
ap.add_argument('--B', help='B1,B2,...（r 段の確定最小。既定は B1..B5 ＋ R≥7 なら B6=104）')
ap.add_argument('--types', help='型を指定（除外の規則は無視）')
ap.add_argument('--all-types', action='store_true', help='下界による除外をしない（試験用）')
ap.add_argument('--no-known', action='store_true', help='部分型の確定値を使わない（試験用。下界は B だけ）')
ap.add_argument('--b6-confirmed', action='store_true', help='B6=104 が確定したら付ける（assumptions.txt の記載が変わるだけ）')
a = ap.parse_args()
R, W = a.R, a.W
if a.B: B = [int(x) for x in a.B.split(',')]
else: B = typelb.B_CONFIRMED[:R - 1] + ([typelb.B6_PROVISIONAL] if R >= 7 else [])
B = B[:R - 1]                                   # R 段の問い合わせに使えるのは R−1 段までの最小
assert B[0] == 0 and all(x <= y for x, y in zip(B, B[1:])), B
known = {} if a.no_known else typelb.KNOWN
lb = typelb.make_lb(B, known)
notes = []
if len(B) >= 6 and B[5] == typelb.B6_PROVISIONAL and not a.b6_confirmed:
    notes.append('B6=104 は暫定（研究室で 6段 ≤102 解なしを確認中）。この B6 を使った型の除外と Matsui の窓による結論は、6段=104 の確定までは暫定')
if len(B) >= 7:
    notes.append(f'B7={B[6]} を使用。7段の最小が {B[6]} と確定していることが前提')

os.makedirs(f'{a.out}/roots', exist_ok=True)
base = open(f'{top}/base/r{R}.cvc', encoding='utf8').read()
only = a.types.split(',') if a.types else None
rows = []
for s in typelb.types(R) if only is None else only:
    assert len(s) == R and '00' not in s and '1' in s, s
    L = lb(s)
    if only is None and not a.all_types and L > W:
        print(f'# 除外 {s}: 下界 {L} > {W}', file=sys.stderr); continue
    act = [k for k in range(1, R + 1) if s[k - 1] == '1']
    lo = {k: 36 if (1 < k < R and s[k - 2] == '0' and s[k] == '0') else 12 for k in act}
    tot = sum(lo.values())
    if tot > W:
        print(f'# 除外 {s}: 段の下限の和 {tot} > {W}', file=sys.stderr); continue
    toks = [('g' if c == '1' else 'z') + str(k) for k, c in enumerate(s, 1)]
    toks += [f'r{k}:{lo[k]}:{W - (tot - lo[k])}' for k in act]
    Bm = {r: b for r, b in enumerate(B, 1)}
    for x in range(1, R + 1):                    # 型の窓の下界（確定値が B_L を超えるものだけ）
        for y in range(x + 1, min(R, x + 4) + 1):
            sub = s[x - 1:y]; v = known.get(sub, 0)
            if v > Bm.get(len(sub), 0) and '1' in sub and v > sum(lo[k] for k in act if x <= k <= y):
                toks.append(f'W{x}-{y}:{v}')
    if s == s[::-1]: toks.append(f'o{act[0]},{act[-1]}')
    for j in range(16):
        name = f't{s}_j{j:02d}'
        open(f'{a.out}/roots/{name}.cvc', 'w', encoding='utf8', newline='\n').write(
            cvcmod.build(base, W, toks + [f'w{act[0]}:{j}']))
        rows.append((s, j, name, L))
    print(f'# {s}: 下界 {L}  トークン {" ".join(toks)}', file=sys.stderr)
# 解く順: j の大きい順（6段の実測で j が大きいほど重い）、同じ j なら下界の小さい型（重い）から
rows.sort(key=lambda r: (-r[1], r[3], r[0]))
Bs = ','.join(map(str, B))
with open(f'{a.out}/roots.tsv', 'w', encoding='utf8', newline='\n') as f:
    for s, j, name, L in rows: f.write(f'{name}\t{s}\t{j}\t{R}\t{W}\t{Bs}\t{L}\n')
with open(f'{a.out}/assumptions.txt', 'w', encoding='utf8', newline='\n') as f:
    f.write(f'R={R} W={W} B={Bs} known={"なし" if a.no_known else "typelb.KNOWN"} 型の除外={"なし" if (a.all_types or only) else "下界 > W"}\n')
    for n in notes: f.write(f'注意: {n}\n')
print(f'{len(rows)} 本（型 {len({r[0] for r in rows})}）  B={Bs}', file=sys.stderr)
for n in notes: print(f'注意: {n}', file=sys.stderr)
