#!/usr/bin/env bash
# Follows chain_main.sh (whose channel A loop keeps running): everything after the scan, at most 5 processes at a time: channel A alongside the scan, channel B, final filter, density limits, step 3, then the OGLE/KMTNet reruns.
cd "$(dirname "$0")/../.."; P=.venv/bin/python; L=data/lensing/chain_o.out; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; say() { echo "$(date) $1" >> $L; }
while pgrep -f "programs/allsky/scan.py" > /dev/null; do sleep 60; done; say "SCAN DONE"
MEM=5G bin/capped $P programs/lensing/chan_b.py run 3 >> data/lensing/chan_b.out 2>&1; say "B DONE"
REV=1 MEM=5G bin/capped $P programs/lensing/chan_a.py run 3 >> data/lensing/chan_a2.out 2>&1; while pgrep -f "programs/lensing/chan_a.py run" > /dev/null; do sleep 30; done; say "A DONE"
MEM=5G bin/capped $P programs/lensing/final_a.py mirror 4 > data/lensing/final_mirror.out 2>&1; MEM=5G bin/capped $P programs/lensing/final_a.py real 4 > data/lensing/final_real.out 2>&1; say "FINAL A DONE"
MEM=6G bin/capped $P -W ignore programs/lensing/forecast.py real 5 > data/lensing/forecast_real.out 2>&1; MEM=6G bin/capped $P -W ignore programs/lensing/forecast.py mirror 5 all > data/lensing/forecast_mirror.out 2>&1; say "FORECAST DONE"
MEM=5G bin/capped $P -W ignore programs/lensing/survivors.py > data/lensing/survivors.out 2>&1; say "SURVIVORS DONE"
MEM=6G bin/capped $P programs/lensing/density.py 5 5000 data/lensing/dens_full.parquet > data/lensing/dens_full.out 2>&1; say "DENSITY DONE"
MEM=5G bin/capped $P programs/lensing/odd.py 5 > data/lensing/odd.out 2>&1; say "ODD DONE"
( MEM=2G bin/capped $P programs/lensing/kmt_get.py $(cat data/kmt/only.txt); MEM=3G bin/capped $P programs/allsky/phot.py data/ogle/need_phot.parquet 2 ) >> $L 2>&1
export PUB=1; MEM=4G bin/capped $P programs/lensing/oscan.py 5 --new >> $L 2>&1; MEM=4G bin/capped $P programs/lensing/oscan.py 5 --null --new >> $L 2>&1; unset PUB; say "O PUB DONE"
MEM=4G bin/capped $P programs/lensing/oscan.py 5 --new >> $L 2>&1; MEM=4G bin/capped $P programs/lensing/oscan.py 5 --null --new >> $L 2>&1; say "CHAIN O DONE"
