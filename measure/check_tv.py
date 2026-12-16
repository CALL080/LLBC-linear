# Reference implementation of the LLBC-128 round function in Python (Section II of the paper, rotation amounts (3, 19),
# MixWord with M_L = S2 output and M_R = S1 output, independent round keys) and a check of the test vectors.
#   python3 -I check_tv.py ../data/tv.txt [path of the compiled llbc_fast]
# A line of tv.txt:  R  P_L P_R  khi_0 klo_0 ... khi_{R-1} klo_{R-1}  =  C_L C_R        (hexadecimal)
# One round with the round key (khi, klo):  (L, R) -> (F_khi(L) ^ R ^ klo,  L ^ khi),
#   F_k(L) = M( S2((L ^ k) <<< 19), S1(L <<< 3) ).
# With the second argument, the output of the C program (llbc_fast tv ...) is compared as well.
import subprocess, sys

S1 = [0x4, 0x7, 0x5, 0x1, 0xC, 0xB, 0xD, 0x8, 0xE, 0xF, 0x6, 0x3, 0xA, 0x9, 0x2, 0x0]
S2 = [0xE, 0xC, 0x8, 0x4, 0xB, 0xD, 0x1, 0x5, 0xF, 0x3, 0xA, 0x2, 0x9, 0x7, 0x0, 0x6]
M64 = (1 << 64) - 1
def rotl(x, r): return ((x << r) | (x >> (64 - r))) & M64
def sub(S, x): return sum(S[(x >> (4 * i)) & 15] << (4 * i) for i in range(16))
def mixword(ML, MR, b1=3, b2=19):
    U0 = rotl(ML ^ MR, b1) ^ ML
    U1 = rotl(U0, b2) ^ ML ^ MR
    U2 = rotl(U1, b1) ^ U0
    return U2 ^ rotl(U2, b2) ^ U1
def F(L, k): return mixword(sub(S2, rotl(L ^ k, 19)), sub(S1, rotl(L, 3)))
def encrypt(L, R, keys):
    for khi, klo in keys: L, R = F(L, khi) ^ R ^ klo, L ^ khi
    return L, R

if __name__ == '__main__':
    binary = sys.argv[2] if len(sys.argv) > 2 else None
    n = bad = 0
    for line in open(sys.argv[1]):
        if not line.strip(): continue
        left, right = line.split('=')
        f = left.split(); rounds = int(f[0]); v = [int(x, 16) for x in f[1:]]
        want = tuple(int(x, 16) for x in right.split())
        got = encrypt(v[0], v[1], [(v[2 + 2 * i], v[3 + 2 * i]) for i in range(rounds)])
        ok = got == want
        if binary:
            out = subprocess.run([binary, 'tv'] + f, capture_output=True, text=True).stdout.split()
            ok = ok and tuple(int(x, 16) for x in out[-2:]) == want
        n += 1; bad += not ok
    print(f'{n} test vectors, {bad} failed' + (' (Python reference and C program)' if binary else ' (Python reference)'))
    sys.exit(1 if bad else 0)
