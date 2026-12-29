#!/bin/sh
# crossing line r_c(q), three workers, after the ferromagnetic runs
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1; PY=$1
while pgrep -f "q_ferro.sh" >/dev/null; do sleep 5; done
$PY frozen_rc.py 0.0,0.03,0.045 540 0 & $PY frozen_rc.py 0.01,0.035,0.05 540 0 & $PY frozen_rc.py 0.02,0.04,0.06 540 0 & wait
