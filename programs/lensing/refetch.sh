#!/usr/bin/env bash
# Ground data that failed before the fix of 18:50. One process at a time; long_events.py get (LONG) is paused while this works.
cd "$(dirname "$0")/../.."; P=".venv/bin/python -W ignore"; L=data/lensing/chain_o.out; LONG=989285; export OMP_NUM_THREADS=1 ASNLIM=440; say() { echo "$(date) $1" >> $L; }
sleep 60; while pgrep -f "massive-dark-lens|position-led" > /dev/null; do sleep 15; done
NASN=8 MEM=2G bin/capped $P programs/lensing/ground_auto.py get --file data/lensing/auto_list2.txt > data/lensing/refetch.out 2>&1; MEM=2G bin/capped $P programs/lensing/pub28.py get >> data/lensing/refetch.out 2>&1; MEM=4G bin/capped $P programs/lensing/ground_auto.py run --file data/lensing/auto_list2.txt > data/lensing/auto2b.out 2>&1; say "ZTF REFETCH DONE"
kill -CONT $LONG 2> /dev/null; sleep $(( $(date -d "tomorrow 01:10" +%s) - $(date +%s) )); while pgrep -f "massive-dark-lens|position-led" > /dev/null; do sleep 15; done
kill -STOP $LONG 2> /dev/null; Q=$(pgrep -f "long_events.py fit" | head -1); [ -n "$Q" ] && kill -STOP $Q
NASN=8 MEM=2G bin/capped $P programs/lensing/ground_auto.py get --file data/lensing/auto_list2.txt >> data/lensing/refetch.out 2>&1; MEM=2G bin/capped $P programs/lensing/pub28.py get >> data/lensing/refetch.out 2>&1; MEM=4G bin/capped $P programs/lensing/ground_auto.py run --file data/lensing/auto_list2.txt > data/lensing/auto2c.out 2>&1
kill -CONT $LONG 2> /dev/null; [ -n "$Q" ] && kill -CONT $Q; say "ASASSN REFETCH DONE"
