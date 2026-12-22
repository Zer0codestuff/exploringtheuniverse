#!/usr/bin/env bash
cd "$(dirname "$0")/../.."; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while pgrep -f "programs/lensing/long_events.py get" > /dev/null; do sleep 20; done
MEM=3G bin/capped .venv/bin/python -W ignore programs/lensing/long_events.py fit > data/lensing/long/fit.out 2>&1; echo "$(date) LONG EVENTS DONE" >> data/lensing/chain_o.out
