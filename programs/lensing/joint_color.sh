#!/usr/bin/env bash
# 4379409552792501376 again with the ZTF colour term: ground test, tail table, joint fits with flat vector and flat scalar parallax priors. Search paused meanwhile (its two processes make room for two here).
cd "$(dirname "$0")/../.."; S=4379409552792501376; O=data/lensing/auto/$S; P=$(pgrep -f "chan_c.py run"); kill -STOP $P; export OMP_NUM_THREADS=1 SYSG=4 SYSR=4 MEM=2G
r() { bin/capped .venv/bin/python -W ignore "$@"; }
MEM=4G r programs/lensing/ground_auto.py run $S > $O/color_run.out 2>&1
r programs/lensing/tail4379.py > $O/tail.out 2>&1
( r programs/lensing/joint_ground.py $S dark 400; PRIOR=scalar r programs/lensing/joint_ground.py $S blend 400 ) > $O/color1.out 2>&1 &
PRIOR=scalar r programs/lensing/joint_ground.py $S dark 400 > $O/color2.out 2>&1 ; wait
kill -CONT $P; echo "$(date) JOINTCOLOR DONE" >> data/lensing/chain_o.out
