#!/usr/bin/env bash
# After chain_o.sh has finished channel A: final filter on real and mirror stars, then the search for motion no binary explains.
cd "$(dirname "$0")/../.."; P=.venv/bin/python; L=data/lensing/chain_o.out; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
until grep -q "A DONE" $L 2>/dev/null; do sleep 60; done
MEM=4G bin/capped $P programs/lensing/final_a.py mirror 2 > data/lensing/final_mirror.out 2>&1; MEM=4G bin/capped $P programs/lensing/final_a.py real 2 > data/lensing/final_real.out 2>&1; echo "$(date) FINAL A DONE" >> $L
until grep -q "CHAIN O DONE" $L; do sleep 60; done
MEM=6G bin/capped $P programs/lensing/density.py 5 5000 data/lensing/dens_full.parquet > data/lensing/dens_full.out 2>&1; echo "$(date) DENSITY DONE" >> $L
MEM=5G bin/capped $P programs/lensing/odd.py 5 > data/lensing/odd.out 2>&1; echo "$(date) ODD DONE" >> $L
