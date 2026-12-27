#!/bin/sh
# runs around the 3D crossing only, one of three side-by-side queues. usage: run_high.sh PYTHON queue
Y=$1
case $2 in
1) $Y sg.py 3 4 af 1500 12 1.2 3 10 5000; $Y sg.py 3 6 af 500 13 1.2 3 10 5000; $Y sg.py 3 8 af 120 14 1.2 3 12 5000;;
2) $Y sg.py 3 10 af 110 15 1.2 3 14 5000;;
3) $Y sg.py 3 12 af 60 15 1.2 3 16 5000;;
esac
