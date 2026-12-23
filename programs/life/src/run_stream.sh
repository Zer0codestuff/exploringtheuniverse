#!/usr/bin/env bash
# Start (or resume) the three stream workers; each restarts after a crash until it reports DONE.
cd "$(dirname "$0")/../../.." || exit 1
for k in 0 1 2; do
  setsid nohup bash -c "for t in \$(seq 200); do MALLOC_ARENA_MAX=2 MEM=3500M bin/capped .venv/bin/python -W ignore programs/life/src/stream.py $k 3 >> data/life/log/s$k.log 2>&1; tail -n1 data/life/log/s$k.log | grep -q '^DONE' && [ \$(grep -c 'LOAD FAIL' data/life/log/s$k.log) -eq \$(cat data/life/log/f$k 2>/dev/null || echo 0) ] && break; grep -c 'LOAD FAIL' data/life/log/s$k.log > data/life/log/f$k; sleep 60; done" > /dev/null 2>&1 &
done
