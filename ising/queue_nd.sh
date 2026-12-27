#!/bin/bash
# larger sizes, three lanes
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
case $1 in
A) python3 run_nd.py 2 2048 6 64 0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4,1.5,1.75,2.0; python3 run_nd.py 2 512 32 64 0.9,1.0,1.1,1.2,1.3 100; python3 run_nd.py 2 1024 20 64 0.9,1.0,1.1,1.2,1.3 100;;
B) python3 run_nd.py 2 4096 3 64 1.0,1.1,1.2,1.3,1.4,2.0,0.8,1.5;;
C) python3 run_nd.py 3 256 3 64 0.35,0.4,0.45,0.5,0.6,0.7,1.0,2.0,0.3,1.5; python3 run_nd.py 3 128 10 64 0.4,0.45,0.5,0.55,0.6 100; python3 run_nd.py 3 64 40 64 0.35,0.4,0.45,0.5,0.6 100;;
esac
