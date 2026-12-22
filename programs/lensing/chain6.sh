#!/usr/bin/env bash
# Steps after the second pass (chan_c.py, still running): final rule on mirror and real, then odd.py. Two processes.
cd "$(dirname "$0")/../.."; P=.venv/bin/python; L=data/lensing/chain_o.out; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; say() { echo "$(date) $1" >> $L; }
while pgrep -f "programs/lensing/chan_c.py run" > /dev/null; do sleep 20; done; say "CHAN C DONE files $(ls data/lensing/jc | wc -l)"
for k in mirror real; do MEM=5G bin/capped $P -W ignore programs/lensing/final2.py $k 2 jc > data/lensing/final2_${k}_jc.out 2>&1; done; say "FINAL2 jc DONE"
MEM=5G bin/capped $P programs/lensing/odd.py 2 > data/lensing/odd.out 2>&1; say "ODD DONE"
