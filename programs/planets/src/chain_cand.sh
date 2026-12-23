#!/bin/bash
# image test of all Gaia planet candidates once the raw windows are complete
cd "$(git rev-parse --show-toplevel)"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while pgrep -f 'candget_win.py' > /dev/null || pgrep -f 'cleanverify' > /dev/null; do sleep 5; done
NP=3 MEM=7G bin/capped .venv/bin/python -W ignore programs/planets/src/candwin.py fit; bin/capped .venv/bin/python -W ignore programs/planets/src/candeval.py; echo CHAINCAND DONE
