#!/bin/bash
# window and spectrum tests of the companions added with the null-parallax stars, then the frozen statistic
cd "$(git rev-parse --show-toplevel)"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P="bin/capped .venv/bin/python -W ignore"; S=programs/planets/src; O=programs/planets/out
while pgrep -f 'halogse.py' > /dev/null; do sleep 3; done
$P $S/winadd.py; cp $O/winlight_halo.csv $O/winlight_halo3.csv; $P $S/winlight.py get halo; $P $S/xpbulk.py $O/xp_ids4.csv 6; cp data/planets/halo/xplight2.parquet data/planets/halo/xplight2_3.parquet; $P $S/xplight2.py
MEM=6G $P $S/winlight.py fit halo; $P $S/halowin.py > $O/halowin4.txt; $P $S/halorob.py > $O/halorob4.txt; echo CHAIN5 DONE
