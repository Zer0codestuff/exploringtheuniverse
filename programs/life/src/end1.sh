#!/usr/bin/env bash
# Waits until all parts of search 1 are DONE, then runs the frozen analysis of search 1 and the final chain of search 4. One lane of search 3 is paused meanwhile (at most 3 processes). Log data/life/log/end1.log
cd "$(dirname "$0")/../../.."; L=data/life/log
while true; do n=0; for k in 0 1 2 3 6; do tail -qn1 $L/s$k.log 2>/dev/null | grep -q DONE && n=$((n+1)); done; [ $n = 5 ] && break; sleep 60; done
echo "$(date +%H:%M) search 1 complete"; sleep 30; P=$(pgrep -f "^.venv/bin/python.*life/src/(epstream.py 0 3|epget.py)"); kill -STOP $P
trap 'kill -CONT $P' EXIT
for c in vet.py final1.py twins.py eptest.py faint.py power.py fastpeak.py; do echo "== $c"; MEM=6G bin/capped .venv/bin/python -W ignore programs/life/src/$c > $L/end_${c%.py}.log 2>&1 || echo "FAILED $c"; done
MEM=3G bin/capped .venv/bin/python -W ignore programs/life/src/memcoef.py > /dev/null 2>&1
bash programs/life/src/covall.sh > $L/covall.log 2>&1; tail -n1 $L/covall.log; echo "$(date +%H:%M) ALLDONE"
