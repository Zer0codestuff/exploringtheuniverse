#!/usr/bin/env bash
# Start (or resume) search 3 when the three workers of search 1 are DONE (waits for them).
cd "$(dirname "$0")/../../.." || exit 1
for k in 0 1 2; do setsid nohup systemd-run --user --scope -q --slice=etu.slice -p MemoryMax=100M bash -c "while [ \"\$(tail -qn1 data/life/log/s$k.log)\" != DONE ]; do sleep 60; done; bash programs/life/src/loop.sh epstream.py $k 3 e$k.log" > /dev/null 2>&1 & done
