#!/bin/bash
# All checks that need only Python 3 (standard library): about two minutes on one core, no network.
#   bash run_checks.sh [work directory]
# Each output is compared with our output in expected/, out/ or sat/r6_w102/.
# Nothing is written inside the repository.
set -e
cd "$(dirname "$0")" || exit 1
T=${1:-$(mktemp -d)}
mkdir -p "$T"
fail=0
same() {   # same <name> <new file> <expected file>
  if diff "$2" "$3" > "$T/$1.diff"; then
    echo "  OK: $1 agrees with $3"
  else
    echo "  FAILED: $1 differs from $3 (see $T/$1.diff)"; fail=1
  fi
}

echo "1. verify_all_claims.py (numbers of the paper, recomputed from its text)"
python3 -I verify_all_claims.py > "$T/verify_all_claims.txt"
tail -1 "$T/verify_all_claims.txt" | sed 's/^/  /'
grep -q '^65 checks, 0 failed' "$T/verify_all_claims.txt" || fail=1

echo "2. check_tables.py (tables of measurements from the raw outputs)"
python3 -I check_tables.py data/measurements > "$T/check_tables.txt"
tail -1 "$T/check_tables.txt" | sed 's/^/  /'
same check_tables "$T/check_tables.txt" expected/check_tables.txt

echo "3. sat/check_journal.py (journals of the seven- and eight-round searches)"
python3 -I sat/check_journal.py sat/r7_w106 sat/r8_w128 sat/r8_w130 sat/r8_w132 > "$T/check_journal.txt"
tail -1 "$T/check_journal.txt" | sed 's/^/  /'
same check_journal "$T/check_journal.txt" expected/check_journal.txt

echo "4. sat/r6_w102/r6_proof_check.py (records of the six-round search)"
mkdir -p "$T/r6"
python3 -I sat/r6_w102/r6_proof_check.py sat/r6_w102/records sat/r6_w102/records/results_first_pass.txt "$T/r6" > "$T/r6_check.txt"
head -1 "$T/r6_check.txt" | sed 's/^/  /'
same r6_check "$T/r6_check.txt" sat/r6_w102/check_output.txt

echo "5. cores_exact.py (exact distributions over all 2^64 round keys, five rotation pairs)"
for f in 10_38 5_19_full 7_45 3_14 9_20; do
  set -- $(echo $f | tr '_' ' ')
  python3 -I cores_exact.py $1 $2 data/cores_gen_$f.tsv > "$T/exact_cores_gen_$f.tsv"
  same exact_cores_gen_$f "$T/exact_cores_gen_$f.tsv" out/exact_cores_gen_$f.tsv
done
python3 -I summarize_exact.py "$T"/exact_cores_gen_*.tsv | sed -E 's|^== .*/exact_|== out/exact_|' > "$T/cores_exact_summary.txt"
same cores_exact_summary "$T/cores_exact_summary.txt" expected/cores_exact_summary.txt

if [ $fail = 0 ]; then echo "all checks passed"; else echo "SOME CHECKS FAILED"; exit 1; fi
