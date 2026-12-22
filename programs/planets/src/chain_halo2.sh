#!/bin/bash
cd "$(git rev-parse --show-toplevel)"; export SMP=halo; P=".venv/bin/python -W ignore"; S=programs/planets/src; O=programs/planets/out
while pgrep -f "cdn.py $O/halo_ids2.csv" >/dev/null; do sleep 5; done
date; $P $S/build.py $O/halo_ids.csv,$O/halo_ids2.csv $O/trhalo.parquet 3; $P $S/halosearch2.py; date; NP=3 $P $S/ebblind.py inject 2; date; echo CHAIN DONE
