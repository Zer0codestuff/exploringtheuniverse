#!/usr/bin/env bash
# Start (or resume) search 3 after search 1 has finished: waits until the three stream logs end with DONE.
cd "$(dirname "$0")/../../.." || exit 1
setsid nohup bash -c '
while [ "$(tail -qn1 data/life/log/s0.log data/life/log/s1.log data/life/log/s2.log | grep -c "^DONE")" -lt 3 ]; do sleep 60; done
for k in 0 1 2; do ( for t in $(seq 200); do MALLOC_ARENA_MAX=2 MEM=3500M bin/capped .venv/bin/python -W ignore programs/life/src/epstream.py $k 3 >> data/life/log/e$k.log 2>&1; tail -n1 data/life/log/e$k.log | grep -q "^DONE" && break; sleep 60; done ) & done; wait' > /dev/null 2>&1 &
