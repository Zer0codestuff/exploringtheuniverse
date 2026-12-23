#!/bin/bash
# last faint candidates: measure, verdicts, orbits of the new singles, lists, injections, group check, node data
cd "$(git rev-parse --show-toplevel)"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P="bin/capped .venv/bin/python -W ignore"; S=programs/planets/src; O=programs/planets/out
until grep -q "GET DONE" $O/candget_win.log; do sleep 10; done
NP=2 MEM=7G $P $S/candwin.py fit; $P $S/candeval.py > $O/candeval.txt; $P $S/candorb.py; SMP=cand $P $S/build.py $O/cand_ids.csv $O/trcand.parquet 1; SMP=cand NP=2 $P $S/ucdblind.py search 100
$P $S/candlistout.py; NP=2 MEM=7G $P $S/candwide.py fit > $O/candwide.log; $P $S/candlistout.py > $O/candlistout.txt; NP=2 MEM=7G $P $S/candinj.py fit > $O/candinj.log
$P $S/candgroup.py bright > $O/candgroup_bright.txt; $P $S/candgroup.py show > $O/candgroup_light.txt; $P $S/candnames.py; MEM=6G $P $S/candnode.py all; echo CHAINFAINT DONE
