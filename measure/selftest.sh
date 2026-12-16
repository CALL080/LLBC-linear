#!/bin/bash
# Builds the C programs and checks them (about one minute on one core; needs gcc with OpenMP and a CPU with AVX2).
#   bash selftest.sh [work directory]
# Nothing is written inside the repository.
set -e
cd "$(dirname "$0")" || exit 1
T=${1:-$(mktemp -d)}
mkdir -p "$T"
echo "1. build"
for p in llbc_fast llbc_lin llbc_lin_g llbc_kr llbc_kr2 llbc_diff; do
  gcc -O3 -march=native -fopenmp -o "$T/$p" $p.c -lm
done
echo "  OK"
echo "2. vector code against scalar code (llbc_fast selftest)"
"$T/llbc_fast" selftest | tail -3 | sed 's/^/  /'
echo "3. test vectors: Python reference (check_tv.py) and C program against ../data/tv.txt"
python3 -I check_tv.py ../data/tv.txt "$T/llbc_fast" | sed 's/^/  /'
echo "4. three rounds, 2^26 texts, first key of ../data/measurements/jobs3.txt: measured against predicted correlation"
head -1 ../data/measurements/jobs3.txt | awk '{ $1 = "selftest"; $3 = 26; print }' > "$T/job.txt"
rm -f "$T/res.tsv"
"$T/llbc_fast" lin "$T/job.txt" "$T/res.tsv" 1 > /dev/null
python3 -I -c "
import sys
m = float(open(sys.argv[1]).read().split()[6]); p = float(open(sys.argv[2]).read().split('\n')[1].split('\t')[3])
s = abs(abs(m) - abs(p)) * 2 ** 13
print(f'  measured {m:.6e}, predicted {p:.6e}, difference {s:.2f} N^-1/2')
sys.exit(0 if s < 4 else 1)" "$T/res.tsv" ../data/measurements/jobs3_pred.tsv
echo "all OK"
