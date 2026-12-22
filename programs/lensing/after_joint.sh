#!/usr/bin/env bash
# One process: window light test and robustness of 4379409552792501376 after the joint fits.
cd "$(dirname "$0")/../.."; while pgrep -f "joint_ground.py" > /dev/null; do sleep 5; done
MEM=4G bin/capped .venv/bin/python -W ignore programs/lensing/survivors.py 4379409552792501376 > data/lensing/surv_4379.out 2>&1; echo "$(date) SURV 4379 DONE" >> data/lensing/chain_o.out
