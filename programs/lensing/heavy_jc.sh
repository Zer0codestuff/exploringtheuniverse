#!/usr/bin/env bash
# Mass limits of the jc passes, after the final rule. One process; long_events.py is paused meanwhile.
cd "$(dirname "$0")/../.."; until grep -q "FINAL2 jc DONE" data/lensing/chain_o.out; do sleep 20; done
Q=$(pgrep -f "long_events.py (get|fit)"); [ -n "$Q" ] && kill -STOP $Q; MEM=4G bin/capped .venv/bin/python -W ignore programs/lensing/pass2_mass.py jc > data/lensing/pass2_mass_jc.out 2>&1; [ -n "$Q" ] && kill -CONT $Q; echo "$(date) MASS jc DONE" >> data/lensing/chain_o.out
