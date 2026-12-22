#!/usr/bin/env bash
# Repeats the survivor tests that failed on archive errors, once the main survivor run has ended.
cd "$(dirname "$0")/../.."; while pgrep -f "lensing/survivors.py" > /dev/null; do sleep 20; done; sleep 60
for k in 1 2; do MEM=4G bin/capped nice .venv/bin/python -W ignore programs/lensing/survivors.py 1784457073519965824 1995583578305878528 4048964900863796992 5842035376687579904 4042375841302532608 >> data/lensing/surv_retry.out 2>&1; grep -q "RuntimeError\|nan, 'f95'" data/lensing/surv_retry.out || break; mv data/lensing/surv_retry.out data/lensing/surv_retry_$k.out; done; echo "$(date) RETRY DONE" >> data/lensing/chain_o.out
