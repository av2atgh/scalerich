#!/bin/sh
# p>0 on the frozen rule, one worker per q
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1; PY=$1
while pgrep -f "frozen_geom.py 420" >/dev/null; do sleep 5; done
for q in 0.02 0.05 0.2; do (for a in "8 20" "16 60" "32 240" "64 330"; do set -- $a; $PY ferro.py frozen$q $1 $2 0; done > results/ferro_q$q.txt 2>&1) & done; wait
