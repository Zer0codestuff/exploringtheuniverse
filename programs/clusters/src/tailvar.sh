#!/usr/bin/env bash
# Round 9: variants of the opened measurement (post hoc checks). Restart safe.
set -euo pipefail
cd "$(dirname "$0")/../../.."; L=data/clusters/r9
run() { export TAILTAG=$1 TAILPAR=$2; p=(); for k in 0 1 2; do MEM=6G bin/capped .venv/bin/python programs/clusters/src/tailrun.py real $k 3 > $L/run_real$1_$k.log 2>&1 & p+=($!); done; for q in "${p[@]}"; do wait $q; done; echo "$1 done $(date +%H:%M)"; }
run _mask '{"mask": 1}'
run _narrow '{"posw": 12.0, "velw": 1.0}'
run _wide '{"posw": 25.0, "velw": 2.0, "shift": 6.0}'
run _shift7 '{"shift": 7.0}'
run _bovy '{"pot": "bovy"}'
run _heavy '{"pot": "heavy"}'
echo VARDONE
