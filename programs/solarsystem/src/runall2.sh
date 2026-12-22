#!/usr/bin/env bash
# waits for the first pass, then runs the second pass in 3 processes
cd "$(git rev-parse --show-toplevel)"
while pgrep -f "solarsystem/src/runbin.py" >/dev/null; do sleep 20; done
for k in 0 1 2; do programs/solarsystem/src/keep.sh data/solarsystem/run2_$k.log 4G .venv/bin/python programs/solarsystem/src/pass2.py $k 3 & done
wait
