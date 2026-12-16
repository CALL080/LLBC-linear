# Table "fourteen triples" of the paper: all (a, b, e) with a, b != 0 for which a.S2(x ^ e) ^ b.S1(x) is constant in x,
# and the distribution of |16 c| over the 3600 triples, c = (1/16) sum_x (-1)^(a.S2(x ^ e) ^ b.S1(x)).
# Cell values are plain 4-bit integers (the S-box tables are indexed by them), so nothing here depends on a bit-order convention.
#   python3 -I triples_check.py
S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
def par(x): return bin(x).count('1') & 1
dist = {}; const = {}
for a in range(1, 16):
    for b in range(1, 16):
        for e in range(16):
            c = sum(1 - 2 * (par(a & S2[x ^ e]) ^ par(b & S1[x])) for x in range(16))
            dist[abs(c)] = dist.get(abs(c), 0) + 1
            if abs(c) == 16: const.setdefault((a, b), []).append((e, '+' if c > 0 else '-'))
print('distribution of |16 c| over', sum(dist.values()), 'triples:', dict(sorted(dist.items())))
print('constant triples:', sum(len(v) for v in const.values()))
for (a, b), es in sorted(const.items()):
    print(f'  a = {a:X}, b = {b:X}: e = ' + ', '.join(f'{e:X}({s})' for e, s in es))
