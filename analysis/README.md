# Analysis programs

Python 3, standard library (`perkey_mc.py` also needs NumPy; `core_gen.py` and `diff_fk_sat.py` call a SAT solver).
The header of each program gives its command line. `bash selftest.sh` runs a smoke test (about five minutes).

| Programs | Purpose |
|---|---|
| `core_lib.py` | round function and the exact fixed-key correlation of one round for rotation amounts (3, 19): a product over 16 cells |
| `ring_tm.py`, `tm_check.py` | the same for any rotation amounts: trace of a product of small matrices; check against the round function |
| `llbc_ks.py` | key schedule of LLBC-128-128 (the map G as a matrix over GF(2)) |
| `triples_check.py`, `sbox_relation.py` | relation between the two S-boxes (the constant triples) |
| `alpha_search.py`, `core_gen.py` | enumeration of one-round masks with few active cells: (3, 19) directly, general rotation amounts with a SAT solver. Outputs: `../data/cores_G8.tsv`, `cores_G9.tsv`, `cores_gen_<b1>_<b2>.tsv` |
| `core_key.py`, `core_hull.py` | one mask: classes of round keys, key-averaged potential |
| `weakkey_count.py`, `coverage_gen.py`, `perkey_mc.py`, `perkey_sum.py` | numbers of weak keys and behaviour for random keys. Outputs: `../data/weakkeys_*.tsv` |
| `weak_master.py`, `kr_rank_check.py` | weak master keys through the key schedule; rank of the guessed key bits over the master key |
| `scenario.py`, `kr_outer_est.py` | data and time of the key recoveries |
| `paper_masks.py` | the masks and cell sets printed in the manuscript |
| `mkjobs*.py`, `compare_pred.py` | job files for the C programs of `../measure/` with the predicted correlations, written before the runs (`../data/measurements/jobs_*`); comparison of results with predictions |
| `diff_fixedkey.py`, `diff_fk_sat.py` | the fixed-key view of differential characteristics (`../data/fk_zero8.tsv`) |

The exact distributions over all 2^64 round keys are computed by `../cores_exact.py`.