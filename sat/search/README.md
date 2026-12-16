# Search for linear trails of LLBC-128-128: model, case split, CNF, driver

Needs Python 3 (standard library) and Kissat. Run the commands in this directory.

    KISSAT=/path/to/kissat bash selftest.sh        # one minute, one core

The selftest checks the encoding of the S-boxes and counters, regenerates the roots of the six-, seven- and eight-round
searches and compares the lists with the recorded ones (`../r7_w106/roots.tsv`, `../r8_w*/roots.tsv`), solves the
minima for two and three rounds, finds the seven-round trail of weight 108 and checks it with `verify.py`, solves four
roots of the seven-round search again, and solves the 16 roots of the six-round type 010101.

## Files

| File | Purpose |
|---|---|
| `base/r<R>.cvc` | linear-trail model of R rounds (R = 2..8) in the CVC language of the SMT solver STP: masks, the transposed MixWord map, one linear approximation table per S-box, the weight of each round and their sum |
| `design.json` | the wiring of one round (S-box tables, rotation amounts, MixWord) from which the base models were generated; read by `../audit/` |
| `scripts/cvcmod.py` | adds conditions to a base model: type (which rounds are active), normal form under rotation, bounds on round weights, fixed masks. The header lists the tokens; each is marked as a case distinction, an implied condition or a restriction |
| `scripts/typelb.py` | lower bound of a type from the minima of its parts; the list of types |
| `scripts/gen78.py` | roots of a search: the types not excluded by the bound, times 16 normal forms |
| `scripts/cvc2cnf.py` | translation of a model to CNF (S-boxes as minimised clause sets, weights by a totalizer; `--matsui` adds the implied window bounds, `--win` restricts a window for a case split), and decoding of a solution |
| `scripts/split.py`, `scripts/adapt.py` | adaptive splitting: solve every piece with a time limit, split a piece that is not decided, record everything in `journal.tsv` |
| `scripts/verify.py` | independent check of a decoded solution (recomputes the masks and the weight from the definition of the round) |
| `scripts/test_encoding.py` | test of the encoding (run by the selftest) |
| `scripts/r6lb.py` | the six-round version of `typelb.py` (kept because `typelb.py` checks itself against it) |

Comments and messages of these programs are in Japanese.

## A complete run

    python3 scripts/gen78.py 7 106 work7                              # roots: work7/roots/*.cvc, work7/roots.tsv
    python3 scripts/adapt.py run work7 --kissat /path/to/kissat --jobs 16 --limit 10800
    python3 scripts/adapt.py status work7
    python3 scripts/adapt.py check work7                               # every split is a partition; all roots closed

`gen78.py <R> <W> <dir> [--B B1,B2,...]` takes the confirmed minima of shorter trails; the defaults are
0, 12, 24, 52, 72 and, from seven rounds on, 104. The eight-round searches were made with
`--B 0,12,24,52,72,104,108`. `adapt.py run` may be interrupted and started again; it continues from the journal.
The journals of our runs are in `../r7_w106/` and `../r8_w*/` (75.8 h, 4.0 h, 44.4 h and 537 h of solver time).

A single instance by hand:

    G=0007601accd98623
    python3 scripts/cvcmod.py 7 108 u.cvc "z1 g2 z3 g4 z5 g6 z7 v2:$G v4:$G v6:$G"   # type 0101010, output masks of rounds 2, 4, 6 fixed
    python3 scripts/cvc2cnf.py u.cvc u.cnf --map u.map --matsui 0,12,24,52,72,104
    kissat -q u.cnf > u.out
    python3 scripts/cvc2cnf.py --decode u.map u.out > u.model
    python3 scripts/verify.py u.model 7 108
