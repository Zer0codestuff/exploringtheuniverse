#!/usr/bin/env bash
# three slots: fake transits (two halves), fault test; then the second half of the fault test, and lane 1 of search 3 goes on. Finished outputs are skipped, so it can be started again.
cd "$(dirname "$0")/../../.."; L=data/life/log; PY="bin/capped data/life/venv/bin/python -W ignore"
V=($(ls data/life/jw/lc/*.npz | xargs -n1 basename | sed 's/.npz//' | grep -v jw02722))
A=(); B=(); for i in "${!V[@]}"; do if (( i % 2 )); then B+=("${V[$i]}"); else A+=("${V[$i]}"); fi; done
( MEM=5G $PY programs/life/src/hyfake.py visit "${A[@]}" > $L/fakeA.log 2>&1; echo END >> $L/fakeA.log; pkill -CONT -f "epstream.py 1 3" ) &
( MEM=5G $PY programs/life/src/hyfake.py visit "${B[@]}" > $L/fakeB.log 2>&1; echo END >> $L/fakeB.log; $PY programs/life/src/hyfault.py 1 2 >> $L/hyfault1.log 2>&1 ) &
( $PY programs/life/src/hyfault.py 0 2 >> $L/hyfault0.log 2>&1 ) &
wait
