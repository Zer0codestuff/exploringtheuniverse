#!/usr/bin/env bash
# after the last bin: census summary, ranking, vetting, limits, masses, node data, hidden-body control
cd "$(git rev-parse --show-toplevel)"; S=programs/solarsystem/src; L=data/solarsystem; r(){ MEM=6G bin/capped .venv/bin/python "$@"; }
while ! grep -q 'all done' $L/master.log; do sleep 20; done
r $S/final.py > $L/final.log 2>&1; r $S/rank.py > $L/rank.log 2>&1; r $S/autovet.py > $L/autovet.log 2>&1; r $S/rank.py > $L/rank.log 2>&1; r $S/limits.py > $L/limits.log 2>&1; r $S/limits2.py > $L/limits2.log 2>&1
r $S/ultra.py > $L/ultra5.log 2>&1; r $S/mknode_ultra.py > $L/mk.log 2>&1; r $L/t1.py > $L/t1.log 2>&1; r $S/hide.py 16 22 21 45 107 7 6 88 > $L/hide.log 2>&1; echo chainC done >> $L/hide.log
