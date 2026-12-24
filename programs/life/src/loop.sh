#!/usr/bin/env bash
# loop.sh <script.py> <k> <n> <log>: run a resumable worker until its log ends with DONE. If the same worker is already running, wait for it first. Started inside an own systemd scope so that
# it survives the end of an agent session (plain setsid did not on 2026-12-23).
cd "$(dirname "$0")/../../.." || exit 1
s=$1; k=$2; n=$3; log=data/life/log/$4
for t in $(seq 200); do
  while pgrep -f "python -W ignore programs/life/src/$s $k $n" > /dev/null; do sleep 20; done
  [ "$t" -gt 1 ] || [ -s "$log" ] && tail -n1 "$log" | grep -q '^DONE' && break
  MALLOC_ARENA_MAX=2 MEM=${MEM:-3500M} bin/capped .venv/bin/python -W ignore "programs/life/src/$s" "$k" "$n" >> "$log" 2>&1
  tail -n1 "$log" | grep -q '^DONE' && break
  sleep 60
done
