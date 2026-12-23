#!/usr/bin/env bash
cd "$(dirname "$0")/../../.." || exit 1
setsid nohup bash -c 'for t in $(seq 100); do MALLOC_ARENA_MAX=2 MEM=2500M bin/capped .venv/bin/python -W ignore programs/life/src/epget.py >> data/life/log/epget.log 2>&1; sleep 60; done' > /dev/null 2>&1 &
