# Six rounds: no linear trail of weight <= 102

Together with the trail of weight 104 (`../trails/R6_trail104_p010101.out`) this gives the minimum 104.

The search was split into 12 types times 16 normal forms (192 roots; `../search/scripts/gen78.py 6 102` regenerates
them).

- **Type 010101** (16 roots): unsatisfiable within seconds. `../search/selftest.sh` solves them; our result is
  `type010101_results.txt` (name, answer, seconds).
- **The other 11 types** (176 roots) were solved with an earlier driver. 135 roots were closed directly; the other 41
  were split by the total weight of a window of rounds, and some pieces again by a single value and by a second window.
  The records are in `records/`, and `r6_proof_check.py` checks them:

      python3 -I r6_proof_check.py records records/results_first_pass.txt <output directory>

  It prints `closed 176 / 176 ... SAT results: 0`, `coverage problems: 0` (our output: `check_output.txt`) and writes
  `r6_provenance.tsv`: for each root, the pieces that close it with their results and solver times.

## Files in `records/`

| File | Content |
|---|---|
| `results_first_pass.txt` | results of the first pass over the 176 roots (name, answer, seconds) |
| `jobs/pieces.tsv`, `jobs2/pieces.tsv` | first split of the open roots: piece, root, window |
| `jobs3/coarse.tsv`, `jobs3/tree2.tsv`, `jobs3/pieces.tsv` | later splits: by single values of the window, and by a second window |
| `pkg/results.txt`, `pkg2/results.txt`, `pkg3/results.txt` | results of the pieces (Kissat 4.0.4). If a name occurs twice, the last line counts |
| `results_painless.txt` | four pieces solved again with the parallel solver Painless; not needed by the check (it can be added with `--extra results_painless.txt painless`) |

## What the check covers

- The intervals of the first split cover the possible range of the window without gap or overlap. The range is from
  the confirmed minimum of the window to 102 minus 12 for every active round outside the window.
- A split by values has exactly one piece for every even value of its interval; a split by a second window covers
  the remaining range of that window.
- Pieces named `red_` are equivalent reformulations of a piece (26 links).
- No piece is satisfiable and every root is closed by its own result or by the results of all its pieces.

The largest solver times are 623,290 s, 522,527 s and 488,599 s (type 011110, single values of the window of
rounds 2 to 4); the total for the split pieces is about 1,420 h.
