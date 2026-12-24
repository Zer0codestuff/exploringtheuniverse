#!/usr/bin/env bash
# Search 4, final chain with the frozen model on all stars streamed so far (about 15 minutes, one process)
cd "$(dirname "$0")/../../.."
for c in "covcoef.py" "covrun.py all" "covvet.py all" "covfinal.py" "covgrav.py" "covgrav2.py" "covnode.py"; do MEM=6G bin/capped .venv/bin/python -W ignore programs/life/src/$c || { echo "FAILED $c"; exit 1; }; done; echo ALLDONE
