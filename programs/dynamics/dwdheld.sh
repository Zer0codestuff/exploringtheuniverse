#!/bin/bash
# Goal F: searches and injections of the three held-out samples, each as soon as its epochs are here (nothing but counts is printed)
D=data/dynamics/dwd; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; P="bin/capped .venv/bin/python -W ignore"
while ! tail -1 $D/sel2.out | grep -q None; do sleep 5; done
$P programs/dynamics/dwdir.py far > $D/ir_far.out 2>&1; $P programs/dynamics/dwdir.py mid > $D/ir_mid.out 2>&1
export SET=far; $P programs/dynamics/dwdfit.py data 0 16 > $D/data16far.out 2>&1; $P programs/dynamics/dwdfit.py inj2 0 16 16 > $D/inj2_16far.out 2>&1
export SET=near; while ! grep -q "^done" $D/dwdget2.out; do sleep 10; done
$P programs/dynamics/dwdfit.py data 17 17.5 > $D/data175.out 2>&1; $P programs/dynamics/dwdfit.py inj2 17 17.5 6 > $D/inj2_175.out 2>&1
export SET=mid; while ! grep -q "^done" $D/dwdget3.out; do sleep 10; done
$P programs/dynamics/dwdfit.py data 16 17.5 > $D/data3.out 2>&1; $P programs/dynamics/dwdfit.py inj2 16 17.5 4 > $D/inj2_3.out 2>&1; echo finished > $D/held.done
