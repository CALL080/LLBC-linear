# Soundness of the search model

An UNSAT answer means "no trail" only if the model loses no genuine trail. `../search/scripts/verify.py` checks the
opposite direction (a solution found is a genuine trail). The programs here test the first one. They use nothing of
`../search/` except where they test it.

| Program | What it does |
|---|---|
| `gen_trail.py` | reads `../search/design.json` (S-box tables, rotation amounts, MixWord wiring), derives the mask relations of a round, generates random genuine trails and recomputes the weight of a given trail |
| `indmodel.py` | a second CNF model of R-round trails, written from `gen_trail.py` only: its own clauses for the S-boxes, XOR chains for MixWord, a sequential counter for the weight |
| `rederive.py` | derives the minima used as inputs of the searches again with `indmodel.py`: value minus 2 must be UNSAT, and for exact values a solution is decoded and re-checked |
| `completeness_test.py` | random trails with all rounds active are fixed in the search tool chain (`gen78.py` root, `cvc2cnf.py`, Kissat): weight exactly W must be SAT, W - 2 UNSAT, window and count conditions SAT only at the exact value, a trail with one flipped bit UNSAT |
| `type_test.py` | the same for types with inactive rounds: a trail of the type is taken from the base model, re-checked independently, normalised as the case split assumes and fixed in the root of that type |

    python3 -I rederive.py ../search/design.json /path/to/kissat <work dir> B2 B3 010
    python3 -I completeness_test.py ../search/design.json ../search /path/to/kissat <work dir> 2
    python3 -I type_test.py ../search/design.json ../search /path/to/kissat <work dir> 7 0110110,0111110 2

The first command takes about a minute, the other two less; `rederive.py` needs much longer for the types of three
and more active rounds.

## Our results

- `completeness_test.py`: 26 cases for six, seven and eight rounds, none unexpected.
- `type_test.py`: all 11 six-round types that were searched with splitting (44 cases), the two seven-round types
  (8 cases) and all 15 eight-round types (30 cases), none unexpected.
- `rederive.py`: B_2 = 12, B_3 = 24 and the types 1, 10, 01 (>= 12), 11, 101 (>= 24), 010 (= 36), 011, 110 (>= 36),
  111 (= 48) agree with the values used. The values for four and five rounds were not derived again with this model.

## Arguments that the tests do not replace

- A type with two consecutive inactive rounds has only the trivial trail: an S-box with output mask 0 has input
  mask 0, so the masks next to an inactive round are equal, and two inactive rounds propagate zero to all rounds.
- The 16 normal forms cover every nonzero mask of the first active round: the form j is defined by the length of the
  longest run of zero cells of the mask read as a ring of 16 cells. The rotation by four bits is a symmetry because
  the round consists of rotations, XORs, S-box layers aligned to cells and key additions only.
- Reversing a trail gives a trail of the same weight, because the mask relation of a round is symmetric in its two
  neighbours. This is used for types that are palindromes.
