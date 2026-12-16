# LLBC-linear

Programs, search models, records and checks for the linear cryptanalysis of the block cipher family LLBC
(LLBC-128-128 and LLBC-128-256), accompanying the manuscript "Linear Cryptanalysis of the LLBC Block Cipher Family:
Exact Fixed-Key Correlations and Weak Keys" (in preparation).

LLBC was proposed by Li, Wei, Pasalic, Li and Fan, "LLBC: A Novel Feistel-Based Low-Latency Block Cipher for IoT
Applications", IEEE Internet of Things Journal 12 (2025), 45583-45595, doi:10.1109/JIOT.2025.3600289.
The repository of our differential analysis of the same cipher is <https://github.com/CALL080/LLBC-Solver>.

Everything needed to check the results is here: the SAT model of linear trails and the programs that split and
solve it, the records of the searches, the programs that enumerate masks and evaluate the correlation formula, the C
programs of the measurements with their raw outputs, and scripts that recompute the numbers from all of this.

## Results in brief

Weights are -log2 of the squared correlation. D is the number of known plaintexts and T the time in encryptions.

**LLBC-128-128** (20 rounds, rotation amounts (3, 19), key schedule of the design paper)

- In the model in which every S-box is approximated independently, the minimum weight of a linear trail is 104 for
  six rounds and 108 for seven rounds, and between 134 and 140 for eight rounds.
- This model does not describe the cipher: the two S-box layers of a round read the same 4-bit cells of the same
  word. The correlation of one round for a fixed round key is given exactly by a product over the 16 cells (a trace of
  a product of small matrices for general rotation amounts). For the masks of the best trails it is zero for most
  round keys.
- Consequently the approximations that reach many rounds exist for a class of weak keys only. The best one found gives
  a key recovery on 11 rounds with D = 2^116.8 and T = 2^113.3 for a fraction 2^-35.2 of the keys.

**LLBC-128-256** (25 rounds, rotation amounts (5, 19), independent round keys assumed)

- All 1,946 enumerated one-round masks with a nonzero key-averaged correlation are evaluated exactly over all 2^64
  round keys. 68 of them are nonzero for every round key; the best of these has weight at most 36 for every key.
- This gives a key recovery on 11 rounds for every key (D = 2^114.8, T = 2^240.9) and on 10 rounds with
  D = 2^115.7, T = 2^177.4. Estimates that use more than one such round multiply the one-round correlations.
- With the key-averaged weight of the best mask (nonzero for 48.67% of the round keys), the estimate reaches 13 rounds
  (D = 2^123.0, T = 2^248.9).

The complete list of numbers, each with the computation that reproduces it, is `expected/verify_all_claims.txt`.

## Conventions

`x <<< r` is a left rotation of a 64-bit word. Cell 0 is the most significant 4-bit cell, and a mask is written in
hexadecimal with the leftmost digit as cell 0. MixWord takes the output of the S2 layer as `M_L` and the output of the
S1 layer as `M_R`, as in the figures of the design paper (the C programs accept `LLBC_ORDER=code` for the other
order). `measure/check_tv.py` is a short reference implementation of the round function with test vectors.

## Quick check (two minutes, Python 3 only)

    bash run_checks.sh

runs, on one core and without network access,

| Step | What it checks | Expected |
|---|---|---|
| `verify_all_claims.py` | every number that follows from the formulas, recomputed by a script written from the text of the manuscript only (no code shared with the programs that produced the results) | `64 checks, 0 failed` |
| `check_tables.py` | the tables of measured correlations and key-recovery experiments, from the raw outputs in `data/measurements/` | `23 checks, 0 failed` |
| `sat/check_journal.py` | the records of the seven- and eight-round searches: every case split is a partition, no piece is satisfiable, every root is closed | `4 of 4 journals prove their bound` |
| `sat/r6_w102/r6_proof_check.py` | the same for the six-round search | `closed 176 / 176` |
| `cores_exact.py` | exact distribution over all 2^64 round keys for every enumerated mask of five rotation pairs | identical to `out/` |

and compares each output with ours (`expected/`, `out/`). The last line is `all checks passed`.

## Reproducing the parts

| Part | Directory | How | Cost |
|---|---|---|---|
| Numbers of the manuscript | `.` | `run_checks.sh` (above) | 2 min |
| Trail search: model, case split, CNF | `sat/search/` | `KISSAT=... bash sat/search/selftest.sh` regenerates the roots of all searches (identical `roots.tsv`), re-solves small instances and checks a decoded trail independently | 1 min; the full searches took about 76 h (7 rounds), 590 h (8 rounds) and 1,400 h (6 rounds) of solver time |
| Soundness of the model | `sat/audit/` | an independent CNF model written from the wiring of the cipher, and tests that feed genuine trails through the search tool chain; see `sat/audit/README.md` | minutes |
| Masks, exact distributions, estimates | `analysis/` | `bash analysis/selftest.sh`; the header of each program gives its command line | 5 min; the enumerations take longer |
| Measurements | `measure/` | `bash measure/selftest.sh` builds the C programs, checks them against the Python reference and the test vectors, and repeats one small measurement | 1 min; the largest runs took 2.5 h on 15 cores (2^40 texts) and 9 h on 16 threads (2^46 texts) |

Requirements: Python 3.8 or later (standard library; `analysis/perkey_mc.py` also needs NumPy); for the SAT parts
[Kissat](https://github.com/arminbiere/kissat) (we used version 4.0.4); for the measurements gcc with OpenMP on a CPU
with AVX2. None of the scripts writes inside the repository or uses the network.

## Contents

    run_checks.sh           all Python-only checks
    verify_all_claims.py    clean-room check of the computed numbers
    check_tables.py         tables of measurements from the raw outputs
    cores_exact.py          exact distribution of a one-round mask over all 2^64 round keys
    summarize_exact.py      summary rows from the outputs of cores_exact.py
    expected/               our outputs of the scripts above
    out/                    exact distributions for all enumerated masks of five rotation pairs
    data/                   enumerated masks, weak-key counts, test vectors
    data/measurements/      job files, predictions written before the runs, raw outputs of the C programs
    analysis/               enumeration of masks, correlation formulas, key schedule, estimates, job generators
    measure/                C programs of the measurements and key-recovery experiments, reference implementation
    sat/                    minimum trail weights: evidence and checkers (sat/README.md)
    sat/search/             base models (CVC), case split, CVC-to-CNF translator, adaptive splitting driver
    sat/audit/              independent model and completeness tests
    sat/r6_w102/ r7_w106/ r8_w128/ r8_w130/ r8_w132/    records of the searches
    sat/trails/             trails of weight 104 (six rounds) and 108 (seven rounds)

## What is not here, and what the results rest on

- The solver runs themselves are not repeated by the scripts; the journals record their results. The CNF files of the
  roots are regenerated by `sat/search/` (the selftest compares the lists of roots); the solver outputs of all pieces
  (about 150 MB) are available on request. The UNSAT answers come without proofs (no DRAT).
- The lower bounds use the minimum weights for one to five rounds (0, 12, 24, 52, 72) and of some short patterns of
  active rounds as inputs (`sat/search/scripts/typelb.py`). `sat/audit/rederive.py` derives them again with the
  independent model; `sat/README.md` says which of them we derived again in this way.
- The list of the 6,015,893 masks with ten active cells (345 MB) is not included; `analysis/core_gen.py` regenerates it.
- Results for LLBC-128-256 assume independent round keys. Estimates over several rounds multiply one-round
  correlations; the measurements in `data/measurements/` test this rule on reduced numbers of rounds.
- Comments and a few messages of the programs in `sat/search/scripts/` are in Japanese; `sat/search/README.md` gives
  their command lines in English.

## License

MIT (see `LICENSE`).
