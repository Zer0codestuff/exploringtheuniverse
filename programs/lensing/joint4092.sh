#!/usr/bin/env bash
# Joint fits of 4092881048951298048 (Gaia + ZTF), epoch download paused.
cd "$(dirname "$0")/../.."; S=4092881048951298048; Q=$(pgrep -f "long_events.py (get|fit)"); [ -n "$Q" ] && kill -STOP $Q; export OMP_NUM_THREADS=1 TIGHT=1 SYSG=4 SYSR=4 MEM=3G; r() { bin/capped .venv/bin/python -W ignore "$@"; }
(r programs/lensing/priorart2.py $S; PRIOR=scalar r programs/lensing/joint_ground.py $S dark 400; r programs/lensing/joint_ground.py $S dark 400; PRIOR=scalar r programs/lensing/joint_ground.py $S blend 400) > data/lensing/auto/$S/joint.out 2>&1; [ -n "$Q" ] && kill -CONT $Q; echo "$(date) JOINT4092 DONE" >> data/lensing/chain_o.out
