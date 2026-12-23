#!/usr/bin/env bash
# Goal A, everything after orbtab.py and orbtest.py fit
cd "$(dirname "$0")/../../.."
o=programs/planets/out
for s in rep ctl gold2 year drift verd mix prob mass desert chk node fig; do
  x=$o/orb$s.txt; [ $s = node ] && x=$o/orbnode.txt; [ $s = fig ] && x=$o/orbfig.txt
  MEM=6G bin/capped .venv/bin/python -W ignore programs/planets/src/orb$s.py > $x 2>&1 || echo "FAIL $s"
done
echo ALL DONE
