#!/usr/bin/env bash
# global ground position offsets: wait for both solves, merge, then A2 of all asteroids with corrected positions
cd "$(git rev-parse --show-toplevel)"; S=programs/solarsystem/src; L=data/solarsystem
while [ "$(grep -l '^done' $L/sb_solve0.log $L/sb_solve1.log | wc -l)" -lt 2 ]; do sleep 10; done
MEM=5G bin/capped .venv/bin/python $S/sysbias.py merge > $L/sb_merge.log 2>&1
for k in 0 1; do MEM=4G bin/capped .venv/bin/python $S/sysbias.py apply $k 2 > $L/sb_apply$k.log 2>&1 & done; wait; echo chainD done >> $L/sb_merge.log
