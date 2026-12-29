#!/usr/bin/env bash
# Goal 1 and search 3 in three slots, each in its own systemd scope (2026-12-29: plain setsid jobs died with the agent session at 15:37). Safe to call again when nothing runs: finished parts are skipped.
cd "$(dirname "$0")/../../.." || exit 1
P="bin/capped data/life/venv/bin/python -W ignore programs/life/src"; L=data/life/log
run() { setsid nohup systemd-run --user --scope -q --slice=etu.slice -p MemoryMax=100M bash -c "$1" > /dev/null 2>&1 & }
run "[ -f data/life/jw/sim/dms_alone.npy ] || $P/hydms_all.py > $L/dms_alone.log 2>&1; $P/hyfault.py 0 2 >> $L/hyfault0.log 2>&1"
run "$P/hyfault.py 1 2 >> $L/hyfault1.log 2>&1; [ -f data/life/jw/sim/K2-18_b_JExoRES.npz ] || $P/hysim.py 0 9 > $L/hysim0.log 2>&1"
run "bash programs/life/src/loop.sh epstream.py 1 3 e1.log; bash programs/life/src/loop.sh epstream.py 2 3 e2.log"
