#!/bin/sh
# one of three side-by-side queues. usage: run_sg.sh PYTHON queue
Y=$1
case $2 in
1) $Y sg.py 3 4 af 600 13 .4 2.6 14 0; $Y sg.py 3 6 af 300 14 .4 2.6 14 0; $Y sg.py 3 8 af 60 16 .4 2.6 18 0;;
2) $Y sg.py 3 4 random 600 13 .4 2.6 14 0; $Y sg.py 3 6 random 300 14 .4 2.6 14 0; $Y sg.py 3 8 af 60 16 .4 2.6 18 1000;;
3) $Y sg.py 2 6 af 600 13 .15 1.2 12 0; $Y sg.py 2 10 af 300 14 .15 1.2 12 0; $Y sg.py 2 16 af 100 15 .15 1.2 14 0; $Y sg.py 3 8 random 60 16 .4 2.6 18 0;;
esac
