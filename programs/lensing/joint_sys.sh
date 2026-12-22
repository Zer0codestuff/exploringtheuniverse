#!/usr/bin/env bash
# joint fits of 4379409552792501376 with a free 2018 zero point of ZTF (prior from 30 comparison stars), with the search paused.
cd "$(dirname "$0")/../.."; P=$(pgrep -f "chan_c.py run"); kill -STOP $P
for m in dark blend; do SYSG=3.2 SYSR=2.0 OMP_NUM_THREADS=1 MEM=3G bin/capped .venv/bin/python -W ignore programs/lensing/joint_ground.py 4379409552792501376 $m 400; done > data/lensing/auto/4379409552792501376/sys.out 2>&1
kill -CONT $P; echo "$(date) JOINTSYS DONE" >> data/lensing/chain_o.out
