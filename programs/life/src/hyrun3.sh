#!/usr/bin/env bash
# fake transits, two halves; the second half of the fault test and lane 1 of search 3 wait (SIGSTOP) and go on by themselves
cd "$(dirname "$0")/../../.."; L=data/life/log; PY="bin/capped data/life/venv/bin/python -W ignore"
V=($(ls data/life/jw/lc/*.npz | xargs -n1 basename | sed 's/.npz//' | grep -v jw02722))
A=(); B=(); for i in "${!V[@]}"; do if (( i % 2 )); then B+=("${V[$i]}"); else A+=("${V[$i]}"); fi; done
pkill -STOP -f "epstream.py 1 3"; pkill -STOP -f "python.*hyfault.py 1 2"
MEM=5G $PY programs/life/src/hyfake.py visit "${A[@]}" > $L/fakeA.log 2>&1 &
MEM=5G $PY programs/life/src/hyfake.py visit "${B[@]}" > $L/fakeB.log 2>&1 &
wait; pkill -CONT -f "python.*hyfault.py 1 2"; pkill -CONT -f "epstream.py 1 3"; echo END >> $L/fakeA.log; echo END >> $L/fakeB.log
