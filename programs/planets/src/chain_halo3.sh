#!/bin/bash
# unbiased controls: build, search (visit null), injections for the new stars only (old halo injections kept)
cd "$(git rev-parse --show-toplevel)"; export SMP=halo; P=".venv/bin/python -W ignore"; S=programs/planets/src; O=programs/planets/out
while pgrep -f "cdn.py $O/halo_ids3.csv" >/dev/null || pgrep -f 'src/halomet.py' >/dev/null; do sleep 5; done
date; $P $S/build.py $O/halo_ids.csv,$O/halo_ids2.csv,$O/halo_ids3.csv $O/trhalo.parquet 3; $P $S/halosearch2.py halo_ids3.csv; date
cp $O/halo_inj.parquet $O/halo_inj1.parquet; NP=3 $P $S/haloinj3.py; date; echo CHAIN DONE
