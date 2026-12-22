#!/usr/bin/env bash
# Keep the faint channel up to date while photpass runs: select, colour test, joint fits of whatever DataLink has delivered.
cd "$(dirname "$0")/../.."; export MEM=4G
while true; do
  touch data/lensing/vet.lock; .venv/bin/python programs/lensing/faint.py select; bin/capped .venv/bin/python programs/lensing/faint.py vet 1 2>&1 | grep -v "Warn\|return"; rm -f data/lensing/vet.lock
  for k in 1 2 3 4; do bin/capped .venv/bin/python programs/lensing/faint.py joint 1; [ -e data/lensing/faint.stop ] && exit; sleep 300; done
done
