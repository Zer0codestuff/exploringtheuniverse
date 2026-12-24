#!/usr/bin/env bash
# Round 9: builds the star table (only from a complete download) and runs everything with 3 processes; stops at the first failure. Restart safe: start it again after any stop.
set -euo pipefail
cd "$(dirname "$0")/../../.."; L=data/clusters/r9
[ -f $L/near.full ] || { MEM=6G bin/capped .venv/bin/python programs/clusters/src/tail.py build > $L/build.log 2>&1; grep -q DONE $L/build.log; touch $L/near.full; }
for m in ${1:-real fake inj}; do
  p=(); for k in 0 1 2; do MEM=5G bin/capped .venv/bin/python programs/clusters/src/tailrun.py $m $k 3 > $L/run_${m}_$k.log 2>&1 & p+=($!); done
  for q in "${p[@]}"; do wait $q; done; echo "$m done $(date +%H:%M)"
done
echo CHAINDONE; touch $L/chain.done
