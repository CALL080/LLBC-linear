# LLBC-128-128 線形モデル（base/rR.cvc）に条件を足す部品。
#
# 記号: γ_k = 第k段の F 出力マスク（= MixWord 出力のマスク）、Fin_k = F の入力マスク。
#   Fin_k = γ_{k-1} ⊕ γ_{k+1}（γ_0 = 入力の L マスク、γ_{R+1} = 出力の R マスク）
#   γ_k = 0 の段は重み 0。
# 変数名は段ごとに +23（Cipher Workbench の生成器と探索キット 2.19.0 で同一。照合済み）。
#
# トークン（空白区切り）。「含意」は解を失わない条件、「制限」は解を失いうる条件（解なしの証明には使えない）。
#   g<k>            γ_k ≠ 0                                   場合分け
#   z<k>            γ_k = 0                                   場合分け
#   n<k>            γ_k の第0ニブル ≠ 0                       4bit 回転の対称性（他の条件がすべて回転で不変なとき）
#   w<k>:<j>        γ_k の回転の正規形の場合 j（0..15）       4bit 回転の対称性。j=0..15 で全部を覆う
#   r<k>:<lo>:<hi>  第k段の重み rw_k ∈ [lo, hi]              含意（lo, hi を正しく選んだとき）
#   W<a>-<b>:<lb>   第a〜b段の重みの和 ≥ lb                   含意（lb が連続 b-a+1 段の確定した最小重み以下のとき）
#                   ※ 和に入るのは r で rw を定義した段だけ。非活性の段は重み 0 なので r を付けなくてよい
#   o<a>,<b>        rw_a ≤ rw_b                               逆向きの対称性（型が左右対称なときだけ）
#   m<k,..>:<file>:<t>  指定段の γ のうち t 個以上が集合（回転で閉じた形に展開）に入る   含意（t を正しく選んだとき）
#   x<k>:<file>     γ_k は集合に入らない                      場合分け
#   a<k>            γ_k の全ニブルが活性                      場合分け（回転で不変）
#   h<k>            γ_k は第0ニブルだけ                       制限
#   c<k>            Fin_k = 0                                  場合分け
import re

M64 = (1 << 64) - 1
Z = "0hex" + "0" * 16
g = lambda k: f"m_xor_{20 + 23 * (k - 1):03d}"
fin = lambda k: f"BVXOR(m_slice_{1 + 23 * (k - 1):03d}_b2, m_xor_{3 + 23 * (k - 1):03d}_b1)"
nib = lambda k, i: f"({g(k)})[{4 * i + 3}:{4 * i}]"

def rotations(reps):
    return sorted({((x << (4 * r)) | (x >> (64 - 4 * r))) & M64 for x in reps for r in range(16)})

def load_set(path):
    return [int(l.split()[0], 16) for l in open(path, encoding='utf8') if l.strip()]

def build(code, W, tokens, root='.'):
    extra = []
    for t in tokens:
        c, a = t[0], t[1:]
        if c == 'g': extra.append(f"ASSERT(NOT({g(int(a))} = {Z}));")
        elif c == 'z': extra.append(f"ASSERT({g(int(a))} = {Z});")
        elif c == 'c': extra.append(f"ASSERT({fin(int(a))} = {Z});")
        elif c == 'n': extra.append(f"ASSERT(NOT({nib(int(a), 0)} = 0hex0));")
        elif c == 'h': extra.append(f"ASSERT(({g(int(a))})[63:4] = 0hex{'0' * 15});")
        elif c == 'a':
            extra += [f"ASSERT(NOT({nib(int(a), i)} = 0hex0));" for i in range(16)]
        elif c == 'w':
            # 正規形: 最長の 0 ニブル連（長さ 15-j）を最上位に置き、第0・第jニブルを活性にする
            k, j = map(int, a.split(':'))
            extra.append(f"ASSERT(NOT({nib(k, 0)} = 0hex0));")
            if j: extra.append(f"ASSERT(NOT({nib(k, j)} = 0hex0));")
            if j < 15: extra.append(f"ASSERT(({g(k)})[63:{4 * j + 4}] = 0hex{'0' * (15 - j)});")
            if j:
                L = 16 - j
                for st in range(16):
                    extra.append("ASSERT(" + " OR ".join(f"NOT({nib(k, (st + u) % 16)} = 0hex0)" for u in range(L)) + ");")
        elif c == 'r':
            k, lo, hi = map(int, a.split(':')); o = 23 * (k - 1)
            terms = ', '.join(f'w_sbox_layer_{5 + o:03d}_s{i}, w_sbox_layer_{7 + o:03d}_s{i}' for i in range(16))
            extra += [f"rw_{k}: BITVECTOR(16);", f"ASSERT(rw_{k} = BVPLUS(16, {terms}));",
                      f"ASSERT(BVLE(0hex{lo:04x}, rw_{k}));", f"ASSERT(BVLE(rw_{k}, 0hex{hi:04x}));"]
        elif c == 'W':
            span, lb = a.split(':'); s, e = map(int, span.split('-')); lb = int(lb)
            have = [k for k in range(s, e + 1) if f"rw_{k}: BITVECTOR(16);" in extra]
            if not have: raise ValueError(f'{t}: rw が定義されていません')
            expr = f"rw_{have[0]}" if len(have) == 1 else f"BVPLUS(16, {', '.join(f'rw_{k}' for k in have)})"
            extra.append(f"ASSERT(BVLE(0hex{lb:04x}, {expr}));")
        elif c == 'o':
            x, y = a.split(','); extra.append(f"ASSERT(BVLE(rw_{x}, rw_{y}));")
        elif c == 'm':
            ks, fn, cnt = a.split(':'); ks = [int(v) for v in ks.split(',')]; cnt = int(cnt)
            vals = rotations(load_set(f"{root}/{fn}"))
            for k in ks:
                extra.append(f"in_{k}: BITVECTOR(1);")
                extra.append(f"ASSERT(in_{k} = IF " + " OR ".join(f"{g(k)} = 0hex{v:016x}" for v in vals) + " THEN 0bin1 ELSE 0bin0 ENDIF);")
            if len(ks) == 1: extra.append(f"ASSERT(in_{ks[0]} = 0bin1);")
            else: extra.append(f"ASSERT(BVLE(0hex{cnt:x}, BVPLUS(4, " + ", ".join(f"0bin000 @ in_{k}" for k in ks) + ")));")
        elif c == 'v':   # v<k>:<hex>  γ_k を値に固定（回転の代表に固定するとき）
            k, h = a.split(':'); extra.append(f"ASSERT({g(int(k))} = 0hex{int(h,16):016x});")
        elif c == 'F':   # F<k>:<hex>  Fin_k を値に固定
            k, h = a.split(':'); extra.append(f"ASSERT({fin(int(k))} = 0hex{int(h,16):016x});")
        elif c == 'K':   # K<k>:<lo>:<hi>  第k段の活性 S-box 数 ∈ [lo, hi]。活性数 = M^T γ_k の活性ニブル数なので、
            #             K<k>:10:32 は「γ_k ∉ S9」、K<k>:1:9 は「γ_k ∈ S9」と同じ（場合分けに使える）
            k, lo, hi = map(int, a.split(':')); o = 23 * (k - 1)
            ind = ", ".join(f"(IF w_sbox_layer_{l + o:03d}_s{i} = 0hex0000 THEN 0hex00 ELSE 0hex01 ENDIF)" for l in (5, 7) for i in range(16))
            extra.append(f"ASSERT(BVLE(0hex{lo:02x}, BVPLUS(8, {ind})));")
            extra.append(f"ASSERT(BVLE(BVPLUS(8, {ind}), 0hex{hi:02x}));")
        elif c == 'x':
            k, fn = a.split(':'); k = int(k)
            vals = rotations(load_set(f"{root}/{fn}"))
            extra.append("ASSERT(NOT(" + " OR ".join(f"{g(k)} = 0hex{v:016x}" for v in vals) + "));")
        else:
            raise ValueError(f'不明なトークン: {t}')
    code, n = re.subn(r"ASSERT\(BVLE\(total_weight, 0hex[0-9a-f]+\)\);", f"ASSERT(BVLE(total_weight, 0hex{W:04x}));", code)
    if n != 1: raise ValueError('重みの上限の行が見つかりません')
    return code.replace("QUERY(FALSE);", "\n".join(extra) + "\nQUERY(FALSE);")

if __name__ == '__main__':
    # 使い方: python3 cvcmod.py <R> <W> <out.cvc> "<tokens>"   （パッケージの最上位で実行）
    import sys
    R, W, out, toks = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4].split()
    open(out, 'w', encoding='utf8', newline='\n').write(build(open(f'base/r{R}.cvc', encoding='utf8').read(), W, toks))
