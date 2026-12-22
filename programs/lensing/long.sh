#!/usr/bin/env bash
# Item 3, one process; starts when the density run has ended.
cd "$(dirname "$0")/../.."; P=.venv/bin/python; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; mkdir -p data/lensing/long
while pgrep -f "programs/lensing/density.py" > /dev/null; do sleep 15; done
MEM=3G bin/capped $P programs/lensing/long_events.py get > data/lensing/long/get.out 2>&1
MEM=3G bin/capped $P -W ignore programs/lensing/long_events.py fit > data/lensing/long/fit.out 2>&1; echo "$(date) LONG EVENTS DONE" >> data/lensing/chain_o.out
