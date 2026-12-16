#!/bin/bash
# Smoke test of the analysis programs (Python 3 standard library; about five minutes on one core).
#   bash selftest.sh [work directory]
# Nothing is written inside the repository.
set -e
cd "$(dirname "$0")" || exit 1
T=${1:-$(mktemp -d)}
mkdir -p "$T"
A=04186493e8109752          # mask of the 11-round attack on LLBC-128-128
echo "1. key schedule (llbc_ks.py)"
python3 -I llbc_ks.py | sed 's/^/  /'
echo "2. relation between the S-boxes (triples_check.py)"
python3 -I triples_check.py | tail -3 | sed 's/^/  /'
echo "3. trace formula for general rotation amounts against the product formula (ring_tm.py test)"
python3 -I ring_tm.py test | tail -2 | sed 's/^/  /'
echo "4. job files and test vectors are regenerated exactly (mkjobs.py)"
python3 -I mkjobs.py "$T" 58c613de50531bb8 > /dev/null
for f in tv.txt:../data/tv.txt jobs3.txt:../data/measurements/jobs3.txt jobs3_pred.tsv:../data/measurements/jobs3_pred.tsv jobs5.txt:../data/measurements/jobs5.txt; do
  cmp -s "$T/${f%%:*}" "${f##*:}" && echo "  OK: ${f%%:*} is identical to ${f##*:}" || { echo "  FAILED: ${f%%:*} differs from ${f##*:}"; exit 1; }
done
echo "5. masks and cells of the key recovery (paper_masks.py), rank over the master key (kr_rank_check.py)"
python3 -I paper_masks.py 3 19 $A | head -4 | sed 's/^/  /'
python3 -I kr_rank_check.py . 4 $A | tail -4 | sed 's/^/  /'
echo "6. a weak master key through the key schedule (weak_master.py)"
python3 -I weak_master.py "$T" wm $A . 4 20 | tail -3 | sed 's/^/  /'
echo "all OK"
