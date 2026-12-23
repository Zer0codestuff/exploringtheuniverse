#!/usr/bin/env bash
# One process: injection test (4379 first, then the published events).
cd "$(dirname "$0")/../.."; P=".venv/bin/python -W ignore"; say() { echo "$(date) $1" >> data/lensing/chain_o.out; }
:
MEM=3G bin/capped $P programs/lensing/inj.py one 4379409552792501376 0.21396 .20463 1.057 .0735 2.915 1. 30 > data/lensing/long/inj_4379.out 2>&1; say "INJ 4379 DONE"
MEM=3G bin/capped $P programs/lensing/inj.py list > data/lensing/long/inj_list.out 2>&1; say "INJ LIST DONE"
MEM=3G bin/capped $P programs/lensing/inj.py run 0 1 > data/lensing/long/inj_run.out 2>&1; say "INJ RUN DONE"
