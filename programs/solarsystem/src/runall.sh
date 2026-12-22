#!/usr/bin/env bash
cd "$(git rev-parse --show-toplevel)"
for k in 0 1 2; do MEM=4G nohup bin/capped .venv/bin/python programs/solarsystem/src/runbin.py $k 3 > data/solarsystem/run_$k.log 2>&1 & done
