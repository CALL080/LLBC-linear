# 6段の型ごとの下界：確定した部分型の最小を、区切り（非重複）と非活性段での重ね合わせで足す
import itertools
m = {1: 0, 2: 12, 3: 24, 4: 52, 5: 72}
known = {'1': 12, '0': 0, '11': 24, '10': 12, '01': 12,
         '010': 36, '011': 36, '110': 36, '111': 48, '101': 24,
         '1010': 54, '0101': 54, '1111': 52, '0110': 52,
         '01110': 72, '01010': 72}
def seg(s):
    if '00' in s: return None
    if set(s) == {'0'}: return 0
    return max(known.get(s, 0), m[len(s)] if len(s) <= 5 else 0)
def lb(s, memo={}):
    if s in memo: return memo[s]
    best = seg(s) if len(s) <= 5 else 0
    for k in range(1, len(s)):           # 区切り：s[:k] + s[k:]
        best = max(best, lb(s[:k]) + lb(s[k:]))
    for k in range(1, len(s) - 1):       # 非活性段 k で重ねる：s[:k+1] + s[k:]
        if s[k] == '0': best = max(best, lb(s[:k + 1]) + lb(s[k:]))
    memo[s] = best; return best
def struct(s):
    # 両隣が段の内側のときだけ Fin が決まる（外側の γ_0・γ_{R+1} は自由なので Fin も自由）
    R = len(s); act = [k for k in range(1, R + 1) if s[k - 1] == '1']; out = []; share = []
    for k in act:
        if not (1 < k < R): continue
        l, r = s[k - 2], s[k]
        if l == '0' and r == '0': out.append(f'{k}:打消(Fin=0)')
        elif l == '0': out.append(f'{k}:Fin=γ{k+1}')
        elif r == '0': out.append(f'{k}:Fin=γ{k-1}')
    for k in act:
        if k + 2 <= R and 1 < k and k + 2 < R and s[k-2] == '0' and s[k] == '1' and s[k+1] == '1' and s[k+2] == '0':
            share.append(f'{k}&{k+2}(Fin=γ{k+1})')
    return ' '.join(out), ' '.join(share)
types = ['010110','011011','011101','011110','011111','101101','101111','110111','111111']
for t in types:
    a, b = struct(t); print(f'{t}  下界 {lb(t):3d}  Fin が決まる段 [{a}]  Fin共有 [{b}]')
