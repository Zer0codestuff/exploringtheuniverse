#!/usr/bin/env bash
# Injection test into the published events' neighbours: photometry from the bulk files, then the fits (one process).
cd "$(dirname "$0")/../.."; P=".venv/bin/python -W ignore"
MEM=3G bin/capped $P programs/lensing/inj.py ready > data/lensing/long/inj_ready.out 2>&1
MEM=3G bin/capped $P programs/lensing/inj.py run 0 1 > data/lensing/long/inj_run.out 2>&1; echo "$(date) INJ RUN DONE" >> data/lensing/chain_o.out
