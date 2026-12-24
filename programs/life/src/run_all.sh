#!/usr/bin/env bash
# Three lanes, one process each (2026-12-23 19:55). Worker 0 of search 1 had lost four hours to a crash, so its files are split in three (region order mod 9 = 0, 3, 6 is the same as mod 3 = 0).
# lane A: search 1 part 0/9;  lane B: search 1 worker 1/3, then part 3/9;  lane C: worker 2/3, then part 6/9;  each lane then goes on with search 3.
# Safe to call again after a stop: finished parts are recognised by DONE at the end of their log.
cd "$(dirname "$0")/../../.." || exit 1
L="bash programs/life/src/loop.sh"
run() { setsid nohup systemd-run --user --scope -q --slice=etu.slice -p MemoryMax=100M bash -c "$1" > /dev/null 2>&1 & }
run "$L stream.py 0 9 s0.log; $L epstream.py 0 3 e0.log"
run "$L stream.py 1 3 s1.log; $L stream.py 3 9 s3.log; $L epstream.py 1 3 e1.log"
run "$L stream.py 2 3 s2.log; $L stream.py 6 9 s6.log; $L epstream.py 2 3 e2.log"
