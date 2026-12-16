# 符号化の独立な検査
#  1. S-box の節: 1024 点すべてで「節を満たす ⇔ LAT ≠ 0 かつ (a,h) が重みと一致」を、
#     verify.py と同じく S-box 表から LAT を作り直して照合する（CVC の表は使わない）
#  2. トータライザ: 小さな和で全割り当てを総当たりし、u[j] ⇔ 和 ≥ j が節から強制されることを確かめる
import itertools, random, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cvc2cnf as C

SA = [14,12,8,4,11,13,1,5,15,3,10,2,9,7,0,6]
SB = [4,7,5,1,12,11,13,8,14,15,6,3,10,9,2,0]
par = lambda x: bin(x).count('1') & 1
def lat(S, u, v): return sum(1 - 2 * (par(u & x) ^ par(v & S[x])) for x in range(16)) // 2

text = open(sys.argv[1] if len(sys.argv) > 1 else 'q/r2_w12.cvc', encoding='utf8').read()
T = C.Translator(text)
# CVC の表と S-box 表の対応を確かめたうえで、節を作る
T.run()
for tb, S in (('lat_sbox_01', SA), ('lat_sbox_02', SB)):
    tab = T.arrays[tb]
    for u in range(16):
        for v in range(16):
            assert tab[(u << 4) | v] == abs(lat(S, u, v)), (tb, u, v)
    allowed = set()
    for u in range(16):
        for v in range(16):
            c = abs(lat(S, u, v))
            if c: w = {8: 0, 4: 2, 2: 4}[c]; allowed.add((u << 4) | v | (int(w >= 2) << 8) | (int(w == 4) << 9))
    cubes = C.qm_cnf(10, allowed)
    for p in range(1024):
        ok = all(any(((p >> b & 1) != (cv >> b & 1)) for b in range(10) if not m >> b & 1) for cv, m in cubes)
        assert ok == (p in allowed), (tb, p)
    print(f'{tb}: 1024 点一致, 節 {len(cubes)}, 許される点 {len(allowed)}')

# トータライザ
def check_tot(n, cap, trials=None):
    t = C.Translator('')
    lits = [t.f.new() for _ in range(n)]
    u = t.build(lits, cap)
    base = t.f.n
    for bits in itertools.product([0, 1], repeat=n):
        s = sum(bits)
        # 入力を固定したとき、u[j] = (s ≥ j) だけが節を満たす（出力は一意に決まる）ことを総当たりで確かめる
        aux = list(range(n + 1, t.f.n + 1))
        sols = []
        assign0 = {lits[i]: bits[i] for i in range(n)}
        # 補助変数は u そのもの（build はトータライザの中間出力も作る）なので全部総当たり
        for ab in itertools.product([0, 1], repeat=len(aux)):
            a = dict(assign0); a.update(zip(aux, ab))
            if all(any((a[abs(l)] == 1) == (l > 0) for l in c) for c in t.f.cl):
                sols.append(tuple(a[x] for x in u))
        want = {tuple(int(min(s, cap) >= j) for j in range(1, len(u) + 1))}
        assert set(sols) == want, (n, cap, bits, sols, want)
    print(f'トータライザ n={n} cap={cap}: 全 {2**n} 通り一致（補助変数 {t.f.n - n}）')

for n, cap in ((3, 10), (4, 10), (4, 2), (5, 3), (6, 4)):
    check_tot(n, cap)
