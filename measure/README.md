# Measurements

C programs (gcc, OpenMP; `llbc_fast.c` needs AVX2). `bash selftest.sh` builds them, compares the vector code with the
scalar code, checks the test vectors of `../data/tv.txt` with the C program and with the Python reference
`check_tv.py`, and repeats one three-round measurement with 2^26 texts.

| Program | Purpose |
|---|---|
| `llbc_fast.c` | correlations and one-sided key recovery, any rotation amounts (`LLBC_B1`, `LLBC_B2`), four blocks at a time |
| `llbc_lin.c`, `llbc_lin_g.c` | correlations, scalar code |
| `llbc_kr.c`, `llbc_kr2.c` | one-sided and two-sided key recovery on LLBC-128-128 |
| `llbc_diff.c` | number of right pairs of a differential for fixed round keys |

The header of each file gives the command line and the format of a job line and of an output line. The job files
and raw outputs of our runs are in `../data/measurements/`. The job files
with the predicted correlations were written by `../analysis/mkjobs*.py` before the runs, and `../check_tables.py`
recomputes the tables of the manuscript from the outputs.

    gcc -O3 -march=native -fopenmp -o llbc_fast llbc_fast.c -lm
    ./llbc_fast lin ../data/measurements/jobs_e7.txt results.tsv 16