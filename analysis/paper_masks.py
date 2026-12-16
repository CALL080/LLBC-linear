# Masks printed in the paper (convention of the paper: a 64-bit word is written as 16 hex digits, digit j from the left = cell j, cell 0 most significant).
#  (1) for every alpha: a^ = A^T alpha (mask on the S2-layer output), b^ = B^T alpha (mask on the S1-layer output), the cell sets J2, J1,
#      and the cells whose component has linear structures;
#  (2) with 'trail': the best trail of one core in the independent model (rotation amounts with b2 - b1 = 0 mod 4):
#      S1-layer input mask v1 (on L <<< b1), S2-layer input mask v2 (on (L ^ k) <<< b2), with (v1 >>> b1) ^ (v2 >>> b2) = 0, and its weight.
#   python3 -I paper_masks.py <b1> <b2> [trail] <alpha hex> ...
import sys, math
b1, b2 = int(sys.argv[1]), int(sys.argv[2]); args = sys.argv[3:]
trail = args and args[0] == 'trail'
if trail: args = args[1:]
M64 = (1 << 64) - 1
S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
def rol(x, k): k %= 64; return ((x << k) | (x >> (64 - k))) & M64 if k else x
def par(x): return bin(x).count('1') & 1
def mixword(ML, MR):
    m1 = MR ^ ML; m2 = rol(m1, b1) ^ ML; m3 = rol(m2, b2) ^ m1; m4 = rol(m3, b1) ^ m2; m5 = rol(m4, b2) ^ m3
    return m4 ^ m5
def lat(T, v, a): return sum(1 - 2 * (par(v & x) ^ par(a & T[x])) for x in range(16))   # 16 * correlation
def ls(T, a): return [d for d in range(1, 16) if len(set(par(a & T[x ^ d]) ^ par(a & T[x]) for x in range(16))) == 1]
def cell(x, j): return x >> (4 * (15 - j)) & 15          # cell j of the paper
def cells(x): return [j for j in range(16) if cell(x, j)]
for a in args:
    g = int(a, 16)
    ah = sum(par(g & mixword(1 << i, 0)) << i for i in range(64)); bh = sum(par(g & mixword(0, 1 << i)) << i for i in range(64))
    J2, J1 = cells(ah), cells(bh)
    L2 = [j for j in J2 if ls(S2, cell(ah, j))]; L1 = [j for j in J1 if ls(S1, cell(bh, j))]
    print(f'alpha = {g:016x}  (rotations {b1}, {b2})')
    print(f'  a^ = A^T alpha = {ah:016x}   J2 = {J2} ({len(J2)} cells), cells with linear structures: {L2}')
    print(f'  b^ = B^T alpha = {bh:016x}   J1 = {J1} ({len(J1)} cells), cells with linear structures: {L1}')
    print(f'  key bits determined: plaintext side {4 * len(J2) - 2 * len(L2)}, ciphertext side {4 * len(J1) - 2 * len(L1)}')
    if trail:
        assert (b2 - b1) % 4 == 0
        q = ((b2 - b1) % 64) // 4
        # z = L <<< b1; S1 cell j reads z_[j]; the S2 layer reads (z ^ kappa) <<< 4q, so S2 cell j - q reads z_[j]
        v1 = 0; tot = 0.0; ntr = 1; nact = 0; rows = []
        for j in range(16):
            bj = cell(bh, j); aj = cell(ah, (j - q) % 16)
            if not aj and not bj: continue
            best = None; opts = []
            for v in range(16):
                c2 = lat(S2, v, aj); c1 = lat(S1, v, bj)
                if c1 == 0 or c2 == 0: continue
                w = -2 * math.log2(abs(c1) / 16) - 2 * math.log2(abs(c2) / 16)
                opts.append((w, v, c1, c2))
            if not opts: print(f'  cell {j}: no trail (a = {aj:x}, b = {bj:x})'); tot = float('inf'); continue
            opts.sort(); w0 = opts[0][0]; same = [o for o in opts if abs(o[0] - w0) < 1e-9]
            tot += w0; ntr *= len(same); nact += (1 if aj else 0) + (1 if bj else 0)
            v1 |= same[0][1] << (4 * (15 - j)); rows.append((j, aj, bj, [o[1] for o in same], same[0][2], same[0][3], w0))
        v2 = rol(v1, b2 - b1)
        assert rol(v1, 64 - b1) ^ rol(v2, 64 - b2) == 0
        print(f'  best trail of the core in the independent model: weight {tot:.2f}, {nact} active S-boxes, {ntr} trail(s) of this weight')
        print(f'    S1 layer: input mask v1 = {v1:016x} (on L <<< {b1}), output mask b^ = {bh:016x}')
        print(f'    S2 layer: input mask v2 = {v2:016x} (on (L ^ k) <<< {b2}), output mask a^ = {ah:016x}')
        for j, aj, bj, vs, c1, c2, w0 in rows:
            print(f'    ring cell {j:2d}: S1 cell {j:2d} b = {bj:x}, S2 cell {(j - q) % 16:2d} a = {aj:x}, input masks of minimum weight {[f"{v:x}" for v in vs]}, 16*cor: S1 {c1:+d}, S2 {c2:+d}, weight {w0:.0f}')
