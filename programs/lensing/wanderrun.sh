#!/usr/bin/env bash
# runs the forecast, one region after the other
cd "$(dirname "$0")/../.."
for r in "$@"; do m=${r%%:*}; g=${r##*:}; bin/capped .venv/bin/python programs/lensing/wanderfc.py $m $g > data/lensing/wander/$m-$g.out 2>&1; done; echo done > data/lensing/wander/run-$1.done
