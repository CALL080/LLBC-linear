#!/bin/bash
# Self-test of the search tool chain: base model -> case split -> CNF -> Kissat -> independent check of a solution.
# Needs python3 (standard library) and Kissat. A few minutes on one core.
#   KISSAT=/path/to/kissat bash selftest.sh [work directory]
# Nothing is written inside the repository; all files go to the work directory.
set -e
cd "$(dirname "$0")" || exit 1
K=${KISSAT:-kissat}
T=${1:-$(mktemp -d)}
mkdir -p "$T"
S=scripts
B5=0,12,24,52,72
B6=$B5,104
solve() {   # solve <cnf> <out>: prints SATISFIABLE / UNSATISFIABLE
  "$K" -q "$1" > "$2" || true
  grep -m1 '^s ' "$2" | cut -d' ' -f2
}
expect() {  # expect <what> <got> <wanted>
  if [ "$2" = "$3" ]; then echo "  OK: $1: $2"; else echo "  FAILED: $1: got $2, expected $3"; exit 1; fi
}

echo "1. Kissat: $("$K" --version)   Python: $(python3 --version 2>&1)"

echo "2. encoding of the S-boxes and of the counters (cvc2cnf.py)"
python3 $S/cvcmod.py 2 12 "$T/r2_w12.cvc" ""
python3 $S/test_encoding.py "$T/r2_w12.cvc" | sed 's/^/  /'

echo "3. the roots of the searches are regenerated exactly"
python3 $S/gen78.py 6 102 "$T/r6" 2> "$T/gen6.log"
expect "six rounds, weight <= 102: number of roots (12 types x 16)" "$(wc -l < "$T/r6/roots.tsv" | tr -d ' ')" 192
python3 $S/gen78.py 7 106 "$T/r7" 2> "$T/gen7.log"
cmp -s "$T/r7/roots.tsv" ../r7_w106/roots.tsv && r=same || r=different
expect "seven rounds, weight <= 106: roots.tsv against ../r7_w106" $r same
for W in 128 130 132; do
  python3 $S/gen78.py 8 $W "$T/r8_$W" --B $B6,108 2> "$T/gen8_$W.log"
  cmp -s "$T/r8_$W/roots.tsv" ../r8_w$W/roots.tsv && r=same || r=different
  expect "eight rounds, weight <= $W: roots.tsv against ../r8_w$W" $r same
done

echo "4. minimum weight for two and three rounds (12 and 24)"
for c in "2 10 UNSATISFIABLE" "2 12 SATISFIABLE" "3 22 UNSATISFIABLE" "3 24 SATISFIABLE"; do
  set -- $c
  python3 $S/cvcmod.py $1 $2 "$T/m$1_$2.cvc" ""
  python3 $S/cvc2cnf.py "$T/m$1_$2.cvc" "$T/m$1_$2.cnf" --map "$T/m$1_$2.map" 2> /dev/null
  expect "$1 rounds, weight <= $2" "$(solve "$T/m$1_$2.cnf" "$T/m$1_$2.out")" $3
done

echo "5. seven rounds: a trail of weight 108 (type 0101010), checked by verify.py; none of weight <= 106 with these masks"
G=0007601accd98623
TOK="z1 g2 z3 g4 z5 g6 z7 v2:$G v4:$G v6:$G"
for c in "108 SATISFIABLE" "106 UNSATISFIABLE"; do
  set -- $c
  python3 $S/cvcmod.py 7 $1 "$T/u$1.cvc" "$TOK"
  python3 $S/cvc2cnf.py "$T/u$1.cvc" "$T/u$1.cnf" --map "$T/u$1.map" --matsui $B6 2> /dev/null
  expect "weight <= $1" "$(solve "$T/u$1.cnf" "$T/u$1.out")" $2
done
python3 $S/cvc2cnf.py --decode "$T/u108.map" "$T/u108.out" > "$T/u108.model"
python3 $S/verify.py "$T/u108.model" 7 108 | tail -2 | sed 's/^/  /'

echo "6. four roots of the seven-round search are solved again (journal: UNSAT in 0.1 to 1.8 s)"
for j in 00 01 02 03; do
  n=t0110110_j$j
  grep -q "^R	$n	UNSAT	" ../r7_w106/journal.tsv || { echo "  FAILED: $n is not UNSAT in the journal"; exit 1; }
  python3 $S/cvc2cnf.py "$T/r7/roots/$n.cvc" "$T/$n.cnf" --map "$T/$n.map" --matsui $B6 2> /dev/null
  expect "$n" "$(solve "$T/$n.cnf" "$T/$n.out")" UNSATISFIABLE
done

echo "7. six rounds, type 010101 (the type of the trail of weight 104): the 16 roots with weight <= 102"
for j in 00 01 02 03 04 05 06 07 08 09 10 11 12 13 14 15; do
  n=t010101_j$j
  python3 $S/cvc2cnf.py "$T/r6/roots/$n.cvc" "$T/$n.cnf" --map "$T/$n.map" --matsui $B5 2> /dev/null
  r=$(solve "$T/$n.cnf" "$T/$n.out")
  [ "$r" = UNSATISFIABLE ] || { echo "  FAILED: $n: $r"; exit 1; }
done
echo "  OK: all 16 UNSATISFIABLE"
echo "all OK"
