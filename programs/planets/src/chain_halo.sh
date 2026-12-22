#!/bin/bash
# halo project: wait for the download, build transits, calibrate (5 folds, all samples), blind search with 100 visit flips, injections
cd "$(git rev-parse --show-toplevel)"; export SMP=halo; P=".venv/bin/python -W ignore"; S=programs/planets/src; O=programs/planets/out
while pgrep -f "cdn.py $O/halo_ids2.csv" >/dev/null || pgrep -f 'ebblind.py inject' >/dev/null; do sleep 10; done
date; $P $S/build.py $O/halo_ids.csv $O/trhalo.parquet 3; date; NP=2 $P $S/ucdcal.py; date; NP=3 $P $S/ucdblind.py search 100; date; echo CHAIN DONE
