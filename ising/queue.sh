#!/bin/zsh
# production queue, 3 lanes, starts when the earlier jobs are done
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
( for R in 8 16 32 64; do python3 runss.py sr $R $((3200/R)) 800 0.18,0.21,0.24,0.27,0.30; done
  OFFSET=5000 python3 runss.py side 64 500 800 0.34,0.35,0.36 x
  python3 runfull.py 8 0.125 8 800 600 1.52,1.55,1.58; python3 runfull.py 8 0.125 16 300 600 1.52,1.55,1.58 ) > results/lane1.log 2>&1 &
( while pgrep -f "^[^ ]*python3 phase.py 16" >/dev/null; do sleep 5; done
  OFFSET=5000 python3 runss.py side 128 260 800 0.345,0.35,0.355 x
  python3 runfull.py 8 0.125 32 100 500 1.52,1.55,1.58 ) > results/lane2.log 2>&1 &
( while pgrep -f "^[^ ]*python3 cpeak.py" >/dev/null; do sleep 5; done
  python3 runss.py side 256 70 600 0.348,0.352
  python3 runfull.py 8 0.125 64 24 400 1.53,1.55,1.57 ) > results/lane3.log 2>&1 &
wait; echo ALLDONE
