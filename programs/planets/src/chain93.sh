#!/bin/bash
cd "$(git rev-parse --show-toplevel)"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P=".venv/bin/python -W ignore"; O=programs/planets/out
bin/capped $P programs/planets/src/pfetch.py $O/ids93.csv EPOCH_ASTROMETRY 2 10; bin/capped $P programs/planets/src/build.py $O/ids93.csv $O/tr93.parquet 1
bin/capped $P programs/planets/src/winlight.py get ucd_93; bin/capped $P programs/planets/src/winlight.py get ucd_93
while pgrep -f nullplx.py > /dev/null; do sleep 5; done; MEM=6G bin/capped $P programs/planets/src/winlight.py fit ucd_93; MEM=6G bin/capped $P programs/planets/src/winlight.py export ucd_93; echo CHAIN93 DONE
