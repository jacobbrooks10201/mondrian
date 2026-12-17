#!/bin/sh
# Final E002 runs with the final solver code. Representatives (symmetry-reduced) for k=9..14, plus
# full (unreduced) runs for k=9..13 to cross-validate the symmetry reduction.
cd /home/jacob/math/mondrian
PY=.venv/bin/python
for k in 9 10 11 12 13; do $PY tools/run_file.py data/rep_k$k.txt $k > logs/final_rep_k$k.log 2>&1; done
for k in 9 10 11 12 13; do $PY tools/run_file.py data/fp_k$k.txt $k > logs/final_full_k$k.log 2>&1; done
[ -s data/rep_k14.txt ] || SYMRED=1 tools/gen 14 > data/rep_k14.txt 2> logs/gen_k14.log
$PY tools/run_file.py data/rep_k14.txt 14 > logs/final_rep_k14.log 2>&1
