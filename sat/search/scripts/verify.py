# 使い方: python3 scripts/verify.py <名前>.out <段数R> <重みの上限W>   （STP が Invalid. を返した解の検算）
# 生成器とは独立な検算: 値の定義（設計の配線）だけから MixWord の転置と LAT を作り、STP の解を照合する
import re, sys, random
SA = [14,12,8,4,11,13,1,5,15,3,10,2,9,7,0,6]   # F: S-box (rotl19(L^K) の側)
SB = [4,7,5,1,12,11,13,8,14,15,6,3,10,9,2,0]   # SBOX_LAYER (rotl3(L) の側)
M64 = (1 << 64) - 1
rotl = lambda x, r: ((x << r) | (x >> (64 - r))) & M64
rotr = lambda x, r: rotl(x, 64 - r)
par = lambda x: bin(x).count('1') & 1
def mixword(X, Y):                       # X = 上位(SB出力), Y = 下位(SA出力)
    x15 = X ^ Y; x13 = rotl(x15, 3) ^ Y; x14 = x15 ^ rotl(x13, 19)
    x20 = rotl(x14, 3) ^ x13; return (x14 ^ rotl(x20, 19)) ^ x20
# 転置: 出力マスク g に対し g.MixWord(X,Y) = a.X ^ b.Y となる (a,b)。線形なので単位ベクトルで求める
colX = [mixword(1 << i, 0) for i in range(64)]; colY = [mixword(0, 1 << i) for i in range(64)]
def mt(g):
    return sum(par(g & colX[i]) << i for i in range(64)), sum(par(g & colY[i]) << i for i in range(64))
for _ in range(200):                     # 転置の正しさを関数の評価で確かめる
    g, X, Y = (random.getrandbits(64) for _ in range(3)); a, b = mt(g)
    assert par(g & mixword(X, Y)) == par(a & X) ^ par(b & Y)
def lat(S, u, v): return sum(1 - 2 * (par(u & x) ^ par(v & S[x])) for x in range(16)) // 2   # -8..8
def lpw(S, u, v):
    c = abs(lat(S, u, v)); assert c, f'LAT=0 u={u} v={v}'
    return {8: 0, 4: 2, 2: 4}[c]
txt = open(sys.argv[1], encoding='utf8').read()
val = {m.group(1): int(m.group(2), 16) if m.group(2).startswith('0x') else int(m.group(2)[4:], 16) if m.group(2).startswith('0hex') else int(m.group(2)[2:], 2)
       for m in re.finditer(r'ASSERT\(\s*(\w+)\s*=\s*(0hex[0-9A-Fa-f]+|0x[0-9A-Fa-f]+|0b[01]+)\s*\);', txt)}
R = int(sys.argv[2]); bound = int(sys.argv[3])
name = lambda stem, n, k: f'm_{stem}_{n + 23 * (k - 1):03d}'
inp = val['m_input_000']; a1, b1 = inp >> 64, inp & M64
gam = {k: val[name('xor', 20, k)] for k in range(1, R + 1)}
out = val[[n for n in val if re.fullmatch(r'm_output_\d+', n)][0]]
gam[0] = a1; gam[R + 1] = out & M64          # 端: 入力の L マスク, 出力の R マスク
assert out >> 64 == gam[R], '出力の L マスク != γ_R'
assert b1 == gam[1], '入力の R マスク != γ_1'
total, rows = 0, []
for k in range(1, R + 1):
    uA, vA = val[name('rotate', 4, k)], val[name('sbox_layer', 5, k)]
    uB, vB = val[name('rotate', 6, k)], val[name('sbox_layer', 7, k)]
    assert mt(gam[k]) == (vB, vA), f'段{k}: S-box 出力マスク != MixWord^T γ'
    fin = rotr(uA, 19) ^ rotr(uB, 3)
    assert fin == gam[k - 1] ^ gam[k + 1], f'段{k}: Fin != γ_(k-1) ^ γ_(k+1)'
    w = 0; act = 0
    for i in range(16):
        for S, u, vv in ((SA, uA, vA), (SB, uB, vB)):
            a, b = (u >> 4 * i) & 15, (vv >> 4 * i) & 15
            if a or b: act += 1; w += lpw(S, a, b)
    total += w; rows.append((k, f'{gam[k]:016x}', act, w))
for r in rows: print('段%d γ=%s 活性S-box %2d 重み %d' % r)
print('合計(独立計算)', total, ' STPの total_weight', val.get('total_weight'), ' 上限', bound)
assert total == val.get('total_weight') and total <= bound
print('OK')
