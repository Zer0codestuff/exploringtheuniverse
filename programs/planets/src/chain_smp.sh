#!/bin/bash
# chain_smp.sh ucd|fgk nflips ninj : build, calibrate, search, inject for one sample
cd "$(git rev-parse --show-toplevel)"; export SMP=$1 NP=${NP:-4}; P=.venv/bin/python; S=programs/planets/src; O=programs/planets/out
[ "$1" = fgk ] && while pgrep -f "cdn.py $O/fgk_ids.csv" >/dev/null; do sleep 10; done
date; [ "$1" = fgk ] && $P $S/build.py $O/fgk_ids.csv $O/trfgk.parquet $NP || $P $S/build.py $O/ucd_ids.csv $O/trucd.parquet $NP
date; NP=${NPC:-3} $P $S/ucdcal.py; date; $P $S/ucdblind.py search $2; date; [ "$3" -gt 0 ] && $P $S/ucdblind.py inject $3; date; echo CHAIN DONE
