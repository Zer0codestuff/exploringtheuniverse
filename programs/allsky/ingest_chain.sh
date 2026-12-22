#!/usr/bin/env bash
# Waits for the running light-curve pass, then the G < 16 epoch ingest (resumes from disk).
cd "$(dirname "$0")/../.."; export CONN=1; touch data/allsky/ingest.lock
while pgrep -f "allsky/photpass.py" >/dev/null; do sleep 30; done
THR=2 MEM=7G bin/capped .venv/bin/python programs/allsky/photpass.py 2 >> data/allsky/photpass.out 2>&1
echo "$(date) PHOT DONE" >> data/allsky/photpass.out
for k in 1 2 3 4; do THR=4 MEM=6G bin/capped .venv/bin/python programs/allsky/ingest.py 2 >> data/allsky/ingest.out 2>&1; sleep 20; done
rm -f data/allsky/ingest.lock; echo "$(date) CHAIN DONE" >> data/allsky/ingest.out
