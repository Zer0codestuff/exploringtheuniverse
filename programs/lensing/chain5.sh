#!/usr/bin/env bash
# Replaces the rest of chain_main4.sh after the density run: looser second pass first, then odd.py and the OGLE/KMTNet reruns. Two processes, so that one more job can run beside it.
cd "$(dirname "$0")/../.."; P=.venv/bin/python; L=data/lensing/chain_o.out; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; say() { echo "$(date) $1" >> $L; }
while pgrep -f "programs/lensing/density.py" > /dev/null; do sleep 15; done; say "DENSITY DONE (chain5)"
for k in mirror real; do MEM=5G bin/capped $P -W ignore programs/lensing/final2.py $k 2 > data/lensing/final2_$k.out 2>&1; done; say "FINAL2 ja20 DONE"
MEM=6G bin/capped $P -W ignore programs/lensing/chan_c.py run 2 > data/lensing/chan_c.out 2>&1; say "CHAN C DONE"
for k in mirror real; do MEM=5G bin/capped $P -W ignore programs/lensing/final2.py $k 2 jc > data/lensing/final2_${k}_jc.out 2>&1; done; say "FINAL2 jc DONE"
MEM=5G bin/capped $P programs/lensing/odd.py 2 > data/lensing/odd.out 2>&1; say "ODD DONE"
