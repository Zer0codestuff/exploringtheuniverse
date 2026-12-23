#!/usr/bin/env bash
# null runs of the linker with moved tracklet dates, one process at a time, after the star epochs
cd "$(git rev-parse --show-toplevel)"; U=data/solarsystem/unk; R(){ MEM=5G bin/capped .venv/bin/python -W ignore programs/solarsystem/src/"$@"; }
while pgrep -f unk_samestar.py > /dev/null; do sleep 3; done
R unk_batch.py 0 > $U/link_0.log 2>&1
for k in -9 7 13 -17; do R unk_batch.py $k > $U/link_$k.log 2>&1; done
while pgrep -f 'unk_weak.py 0' > /dev/null; do sleep 3; done
for k in -9 7 13; do R unk_weak.py $k 12 > $U/weak_$k.log 2>&1; done
echo done > $U/chainH.done
