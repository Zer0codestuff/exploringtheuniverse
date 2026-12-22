#!/usr/bin/env bash
cd "$(dirname "$0")/../.."; Q=$(pgrep -f "long_events.py (get|fit)"); [ -n "$Q" ] && kill -STOP $Q; NASN=8 MEM=4G bin/capped .venv/bin/python -W ignore programs/lensing/ground_auto.py all 1823388856154896768 1784457073519965824 1995583578305878528 > data/lensing/colorcheck.out 2>&1; [ -n "$Q" ] && kill -CONT $Q; echo "$(date) COLORCHECK DONE" >> data/lensing/chain_o.out
