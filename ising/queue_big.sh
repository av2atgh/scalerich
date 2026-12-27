#!/bin/bash
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
case $1 in
A) python3 run_nd.py 2 8192 2 64 1.2,1.3,1.4,2.0;;
B) python3 run_nd.py 3 384 2 64 0.45,0.5,1.0; python3 run_nd.py 3 256 4 64 0.5,1.0,1.5 50; python3 run_nd.py 3 256 3 512 0.5,1.0;;
esac
