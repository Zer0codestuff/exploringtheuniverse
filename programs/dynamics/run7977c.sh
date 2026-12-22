#!/bin/bash
# final variants; output data/dynamics/hd7977c.txt
export NUMBA_NUM_THREADS=3 OMP_NUM_THREADS=2
P="bin/capped .venv/bin/python programs/dynamics/hd7977c.py"
while read -r a; do MEM=6G $P $a 2>&1 | tail -1; done <<X > data/dynamics/hd7977c.txt
base 1e8
notyc 6e7 tycho=0
outlier 6e7 terr=10
novel 3e7 vel=0
novelty 1e7 vel=0 tycho=0
nophot 6e7 phot=0
flat 4e7 prior=flat
norv 4e7 rvs=0
nofix 4e7 fixcen=0
img2x 4e7 sfac=2
img2xnotyc 4e7 sfac=2 tycho=0
