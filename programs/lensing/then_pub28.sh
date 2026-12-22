#!/usr/bin/env bash
# After the ground test of auto_list2: ground light curves of the 28 published candidates, with the epoch download paused.
cd "$(dirname "$0")/../.."; until grep -q "AUTO2 DONE" data/lensing/chain_o.out; do sleep 10; done
kill -STOP 989285 2> /dev/null; ASNLIM=440 MEM=2G bin/capped .venv/bin/python -W ignore programs/lensing/pub28.py get > data/lensing/pub28.out 2>&1; kill -CONT 989285 2> /dev/null; echo "$(date) PUB28 DONE" >> data/lensing/chain_o.out
