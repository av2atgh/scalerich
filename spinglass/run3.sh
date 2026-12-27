#!/bin/sh
# three independent blocks at large R, side by side. usage: run3.sh PYTHON SECONDS
export OMP_NUM_THREADS=1
$1 stiffness.py side af $2 1 & $1 stiffness.py side af $2 2 & $1 stiffness.py side random $2 1 & wait
$1 fit.py side af; $1 fit.py side random
