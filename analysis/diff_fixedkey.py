# Fixed-key view of a differential characteristic of LLBC-128-128 (rotations 3 / 19: both S-box layers read the same 4-bit cells).
# In an active cell the same input difference d enters S1 (value u) and S2 (value u ^ e, e = key cell). With output differences b1, b2:
#   exact probability over u for a fixed key cell e:  |{u in X1 : u ^ e in X2}| / 16,   X1 = {u : S1(u)^S1(u^d) = b1},  X2 likewise for S2;
#   the independent-layer (Markov) value is |X1| |X2| / 256, the average of the exact value over e.
# A characteristic is impossible for a round key as soon as one cell has exact probability 0 (this needs no independence between rounds).
#   python3 -I diff_fixedkey.py <characteristic json> ...
import sys, json, math, collections
S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
def X(S, d, b): return [u for u in range(16) if S[u] ^ S[u ^ d] == b]
for path in sys.argv[1:]:
    ch = json.load(open(path)); sb = collections.defaultdict(dict)
    for s in ch['sbox']: sb[s['r']][(s['layer'], s['nib'])] = (s['in'], s['out'], s['w'])
    R = len(sb)
    # offset between the S1 cell and the S2 cell that read the same bits
    offs = [o for o in range(16) if all(sb[r][(1, i)][0] == sb[r][(2, (i + o) % 16)][0] for r in sb for i in range(16))]
    print(path, 'rounds', R, 'cell offsets consistent with the input differences:', offs)
    o = offs[0]; tot_w = 0; lg_frac = 0.0; lg_best = 0.0; lg_worst = 0.0; cells = 0; hist = collections.Counter(); per_round = []
    for r in sorted(sb):
        rf = 0.0; rc = 0; rw = 0
        for i in range(16):
            d, b1, w1 = sb[r][(1, i)]; d2, b2, w2 = sb[r][(2, (i + o) % 16)]
            if d == 0: continue
            X1 = X(S1, d, b1); X2 = set(X(S2, d, b2)); assert X1 and X2
            n = [sum(1 for u in X1 if u ^ e in X2) for e in range(16)]
            assert sum(n) == len(X1) * len(X2)
            good = [v for v in n if v]; cells += 1; rc += 1; tot_w += w1 + w2; rw += w1 + w2
            f = len(good) / 16; lg_frac += math.log2(f); rf += math.log2(f)
            lg_best += math.log2(max(good) / 16); lg_worst += math.log2(min(good) / 16)
            hist[(len(X1), len(X2), len(good), tuple(sorted(set(good))))] += 1
        per_round.append((r, rc, rw, rf))
    print(f'  active cells {cells} (= {2 * cells} active S-boxes), weight in the independent-layer model {tot_w}')
    print(f'  fraction of keys for which every cell is possible: 2^{lg_frac:.2f} (product over cells; rigorous upper bound on the keys with nonzero probability)')
    print(f'  product of the exact cell probabilities for such keys: between 2^{lg_worst:.2f} and 2^{lg_best:.2f} (rounds treated as independent)')
    print('  per round (round, active cells, model weight, log2 fraction of good round keys):', ' '.join(f'({r},{c},{w},{f:.1f})' for r, c, w, f in per_round))
    print('  cell types (|X1|, |X2|, good key cells of 16, exact counts for good keys): ', dict(hist))
