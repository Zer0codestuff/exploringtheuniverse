#!/usr/bin/env bash
# When survivors.py has ended: resume the epoch download (paused), wait for it, then the ground test of the remaining new stars. One process at a time.
cd "$(dirname "$0")/../.."; while pgrep -f "programs/lensing/survivors.py" > /dev/null; do sleep 5; done
kill -STOP 989285; NASN=8 ASNLIM=250 MEM=3G bin/capped .venv/bin/python -W ignore programs/lensing/ground_auto.py all --file data/lensing/auto_list2.txt > data/lensing/auto2.out 2>&1; kill -CONT 989285; echo "$(date) AUTO2 DONE" >> data/lensing/chain_o.out
