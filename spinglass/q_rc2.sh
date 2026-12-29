#!/bin/sh
# more samples near the end of the crossing line, then the remaining spin runs
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1; PY=$1; Z=64,128,256,512,1024
$PY frozen_rc.py 0.03,0.0375 560 1 $Z & $PY frozen_rc.py 0.035,0.0425 560 1 $Z & $PY frozen_rc.py 0.0325,0.04 560 1 $Z & wait
H=2.7,3,3.4,4,5,7,10,16,24,40,64,100
(for a in "8 10" "16 30" "32 120" "64 200"; do set -- $a; $PY ferro.py side $1 $2 0; done) &
(for a in "8 10" "16 30" "32 120" "64 200"; do set -- $a; $PY ferro.py frozen0.2 $1 $2 1 $H; done) &
(for a in "8 10" "16 30" "32 120" "64 200"; do set -- $a; $PY ferro.py frozen0.1 $1 $2 1 $H; done) &
wait
