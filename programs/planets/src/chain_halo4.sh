#!/bin/bash
# stars with null parallax in gaia_source: epochs, metallicity and mass, search, injections
cd "$(git rev-parse --show-toplevel)"; export SMP=halo OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P="bin/capped .venv/bin/python -W ignore"; S=programs/planets/src; O=programs/planets/out
$P $S/cdn.py $O/halo_ids4.csv 2; cp data/planets/halo/host.parquet data/planets/halo/host3.parquet; $P $S/halomet.py | head -8
while pgrep -f 'winlight.py' > /dev/null; do sleep 5; done
$P $S/build.py $O/halo_ids4.csv $O/trhalo4.parquet 3; cp $O/trhalo.parquet $O/trhalo3.parquet
.venv/bin/python -c "import pandas as pd; O='$O/'; a=pd.read_parquet(O+'trhalo3.parquet'); b=pd.read_parquet(O+'trhalo4.parquet'); pd.concat([a,b[~b.sid.isin(a.sid.unique())]]).to_parquet(O+'trhalo.parquet')"
$P $S/halosearch2.py halo_ids4.csv; cp $O/halo_inj.parquet $O/halo_inj3.parquet; NP=3 $P $S/haloinj4.py; echo CHAIN4 DONE
