# Key schedule of LLBC-128-128 as specified in the design paper (Section II of our paper):
#   K_{j+2} = G(G(K_{j+1})) ^ K_j ^ RC_j,
#   G(w0 || w1 || w2 || w3) = ((w0 <<< 3) ^ w2) || ((w1 <<< 1) ^ w3) || (w0 <<< 3) || (w1 <<< 1)
# with 16-bit words, w0 the most significant one, and rotations of 16-bit words.
# G is linear over GF(2); G_matrix gives it as a matrix. Bit 0 is the least significant bit of the 64-bit word.
#   python3 -I llbc_ks.py        -> self-test
M16 = 0xFFFF

def rot16(x, r): return ((x << r) | (x >> (16 - r))) & M16

def G(x):
    w0, w1, w2, w3 = (x >> 48) & M16, (x >> 32) & M16, (x >> 16) & M16, x & M16
    a, b = rot16(w0, 3), rot16(w1, 1)
    return ((a ^ w2) << 48) | ((b ^ w3) << 32) | (a << 16) | b

def G_matrix(width=64, order='msb'):
    """One application of G: output bit b -> mask of the input bits whose XOR it is."""
    assert width == 64 and order == 'msb'
    cols = [G(1 << i) for i in range(64)]
    return {b: sum(((cols[i] >> b) & 1) << i for i in range(64)) for b in range(64)}

def round_keys(K0, K1, count, rc=None):
    """K_0, K_1, ..., K_{count-1}; rc[j] = RC_j (default: all zero)."""
    K = [K0, K1]
    while len(K) < count:
        j = len(K) - 2
        K.append(G(G(K[j + 1])) ^ K[j] ^ (rc[j] if rc else 0))
    return K[:count]

if __name__ == '__main__':
    import random
    rng = random.Random(1); GM = G_matrix()
    for _ in range(1000):
        x, y = rng.getrandbits(64), rng.getrandbits(64)
        assert G(x ^ y) == G(x) ^ G(y)
        assert G(x) == sum((bin(GM[b] & x).count('1') & 1) << b for b in range(64))
    assert G(0x8000000000000000) == 0x0004000000040000 and G(0x0000000000000001) == 0x0000000100000000
    print('llbc_ks: G is linear and agrees with its matrix on 1000 random words')
