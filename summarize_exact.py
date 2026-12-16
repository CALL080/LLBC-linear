#!/usr/bin/env python3
"""Summary of the outputs of cores_exact.py (one file per rotation pair): the rows of the tables "cmp" and "rotpairs".

    python3 -I summarize_exact.py <exact_*.tsv> ...
"""
import sys
for name in sys.argv[1:]:
    L = [l.rstrip('\n').split('\t') for l in open(name)]; head = L[0][0]; R = [r for r in L[2:] if len(r) >= 10]
    bad = [r for r in L[2:] if len(r) < 10]
    act = lambda r: int(r[1]) + int(r[2])
    print(f'== {name}\n   {head}')
    print(f'   masks with a nonzero key-averaged correlation: {len(R)}' + (f'; not computed: {len(bad)}' if bad else '') + f'; largest number of partial products: {max(int(r[9]) for r in R)}')
    for lim in sorted(set(act(r) for r in R)):
        S = [r for r in R if act(r) == lim]; allk = [r for r in S if r[4] == 'all keys']
        print(f'   {lim} active S-boxes: {len(S)} masks; nonzero for all keys: {len(allk)}; smallest key-averaged weight {min(float(r[3]) for r in S):.2f}; smallest weight for a key {min(float(r[5]) for r in S):.2f}')
    for cap in (14, 99):
        S = [r for r in R if act(r) <= cap]
        if not S: continue
        b = min(S, key=lambda r: float(r[3])); fr = b[4] if b[4] == 'all keys' else f'{100 * float(b[4]):.2f}%'
        print(f'   up to {cap if cap < 99 else "all"} active S-boxes: {len(S)} masks; smallest key-averaged weight {float(b[3]):.2f} ({b[0]}): nonzero for {fr} of the keys, weights {b[5]} .. {b[7]}, median {b[6]}')
    allk = sorted((r for r in R if r[4] == 'all keys'), key=lambda r: float(r[3]))
    if allk:
        print(f'   nonzero for ALL keys: {len(allk)} masks; best by key-averaged weight: ' + '; '.join(f'{r[0]} ({r[3]}, weights {r[5]}..{r[7]})' for r in allk[:4]))
        print(f'   smallest largest-weight among them: ' + '; '.join(f'{r[0]} (max {r[7]}, avg {r[3]})' for r in sorted(allk, key=lambda r: (float(r[7]), float(r[3])))[:4]))
