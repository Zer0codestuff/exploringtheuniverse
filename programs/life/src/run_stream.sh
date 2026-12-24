#!/usr/bin/env bash
# Start (or resume) the three workers of search 1. Safe to call again: a second supervisor waits for a running worker and then finds DONE.
cd "$(dirname "$0")/../../.." || exit 1
for k in 0 1 2; do setsid nohup systemd-run --user --scope -q --slice=etu.slice -p MemoryMax=100M bash programs/life/src/loop.sh stream.py $k 3 s$k.log > /dev/null 2>&1 & done
