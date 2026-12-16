#!/usr/bin/env python3
"""Replay of a search journal: does it prove "no linear trail of R rounds with weight <= W"?

    python3 -I check_journal.py <directory with roots.tsv and journal.tsv> ...

Written independently of the search scripts (scripts_search/). It checks, from the two files only:
 1. Roots. The activity patterns ("types": which rounds have a nonzero output mask of the round function) that are not
    excluded by the lower bound below are exactly the types of roots.tsv, each with the 16 rotation classes j = 0..15.
 2. Splits. Every split of a piece replaces one window constraint by consecutive ranges that cover the range of the
    parent without gap or overlap, and leaves the other constraints unchanged.
 3. Results. No piece is SAT, and every root is closed: it is UNSAT itself, or one of its splits has only closed children.

Inputs taken as given (established by earlier exhaustive searches, see README): the minima B_1..B_{R-1} for fewer rounds
(column 6 of roots.tsv) and the minima KNOWN of the short patterns.
A window "a-b:lo:hi" bounds the total weight of rounds a..b; a window "na-b:lo:hi" bounds a count in these rounds.
"""
import sys, itertools, collections

KNOWN = {'1': 12, '0': 0, '11': 24, '10': 12, '01': 12, '010': 36, '011': 36, '110': 36, '111': 48, '101': 24,
         '1010': 54, '0101': 54, '1111': 52, '0110': 52, '01110': 72, '01010': 72}

def lower_bound(B):
    m = dict(enumerate(B, 1)); memo = {}
    def whole(s): return 0 if '1' not in s else max(KNOWN.get(s, 0), m.get(len(s), 0))
    def lb(s):
        if s not in memo:
            best = whole(s)
            for k in range(1, len(s)): best = max(best, lb(s[:k]) + lb(s[k:]))            # two consecutive parts
            for k in range(1, len(s) - 1):
                if s[k] == '0': best = max(best, lb(s[:k + 1]) + lb(s[k:]))             # parts sharing an inactive round
            memo[s] = best
        return memo[s]
    return lb

def all_types(R):          # no two consecutive inactive rounds (forces the trivial trail), up to reversal
    out = []
    for p in itertools.product('01', repeat=R):
        s = ''.join(p)
        if '1' in s and '00' not in s and s <= s[::-1]: out.append(s)
    return out

def check(d):
    err = []
    roots = [l.rstrip('\n').split('\t') for l in open(f'{d}/roots.tsv', encoding='utf8') if l.strip()]
    R, W = int(roots[0][3]), int(roots[0][4]); B = [int(x) for x in roots[0][5].split(',')]
    assert all((int(r[3]), int(r[4]), r[5]) == (R, W, roots[0][5]) for r in roots) and len(B) == R - 1
    lb = lower_bound(B); keep = []
    for s in all_types(R):
        act = [k for k in range(R) if s[k] == '1']
        floor = sum(36 if (0 < k < R - 1 and s[k - 1] == '0' and s[k + 1] == '0') else 12 for k in act)
        if lb(s) <= W and floor <= W: keep.append(s)
    got = collections.defaultdict(set)
    for r in roots: got[r[1]].add(int(r[2]))
    if set(got) != set(keep): err.append(f'types differ: roots {sorted(got)} / expected {sorted(keep)}')
    if any(v != set(range(16)) for v in got.values()): err.append('a type lacks one of the 16 rotation classes')
    if any(r[0] != f't{r[1]}_j{int(r[2]):02d}' for r in roots): err.append('root name does not match type and class')

    cons, splits, res = {}, collections.defaultdict(list), collections.defaultdict(list)
    for l in open(f'{d}/journal.tsv', encoding='utf8'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'P':
            c = {}
            if f[4] != '-':
                for t in f[4].split(','):
                    w, lo, hi = t.split(':'); c[w] = (int(lo), int(hi))
            cons[f[1]] = (f[3], c)
        elif f[0] == 'S': splits[f[1]].append((f[2], f[3].split(',')))
        elif f[0] == 'R': res[f[1]].append((f[2], float(f[3])))
        else: err.append(f'unknown line type {f[0]}')
    nsplit = 0; ntop = collections.Counter()
    for par, L in splits.items():
        for win, ch in L:
            nsplit += 1; pc = cons[par][1]; rng = []
            for c in ch:
                if c not in cons or cons[c][0] != par: err.append(f'{c}: not recorded as a child of {par}'); continue
                cc = cons[c][1]
                if win not in cc or {k: v for k, v in cc.items() if k != win} != {k: v for k, v in pc.items() if k != win}:
                    err.append(f'{c}: constraints other than {win} differ from the parent')
                else: rng.append(cc[win])
            rng.sort()
            if any(a[1] + 1 != b[0] for a, b in zip(rng, rng[1:])): err.append(f'{par} split on {win}: gap or overlap {rng}')
            lo, hi = pc.get(win, (0, None))
            if rng[0][0] != lo: err.append(f'{par} split on {win}: starts at {rng[0][0]}, parent at {lo}')
            if hi is None:
                if win[0] == 'n': ntop[rng[-1][1]] += 1
                elif rng[-1][1] != W: err.append(f'{par} split on {win}: ends at {rng[-1][1]}, not at W = {W}')
            elif rng[-1][1] != hi: err.append(f'{par} split on {win}: ends at {rng[-1][1]}, parent at {hi}')
    sat = [p for p, L in res.items() if any(s == 'SAT' for s, _ in L)]
    if sat: err.append(f'SAT pieces: {sat[:5]}')
    used = set()
    def closed(p):
        if any(s == 'UNSAT' for s, _ in res.get(p, [])): used.add(p); return True
        return any(all([closed(c) for c in ch]) for _, ch in splits.get(p, []))
    open_roots = [r[0] for r in roots if not closed(r[0])]
    if open_roots: err.append(f'{len(open_roots)} roots not closed: {open_roots[:5]}')
    unsat = sum(1 for L in res.values() if any(s == 'UNSAT' for s, _ in L))
    secs = sum(t for L in res.values() for s, t in L)
    print(f'{d}: R = {R}, W = {W}, B = {B}')
    print(f'   types: {len(all_types(R))} up to reversal, {len(keep)} not excluded by the lower bound: ' + ' '.join(f'{s}:{lb(s)}' for s in keep))
    print(f'   roots {len(roots)}; pieces {len(cons)}; splits {nsplit} (all partitions); UNSAT results {unsat}, of which {len(used)} close the roots; SAT 0; recorded solver time {secs / 3600:.1f} h')
    if ntop: print(f'   count windows without a parent range end at: {dict(ntop)} (upper end is the largest possible count)')
    print('   ' + ('OK: every root is closed, so no trail of this many rounds has weight <= ' + str(W) if not err else 'FAILED: ' + '; '.join(err[:6])))
    return not err

if __name__ == '__main__':
    ok = [check(d) for d in sys.argv[1:]]
    print(f'{sum(ok)} of {len(ok)} journals prove their bound')
    sys.exit(0 if all(ok) else 1)
