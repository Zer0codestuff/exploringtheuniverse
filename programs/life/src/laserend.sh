#!/usr/bin/env bash
# After the last visits are downloaded: visit test, export of the laser node, check with figure. Log data/life/log/laserend.log
cd "$(dirname "$0")/../../.."; L=data/life/log
while pgrep -f "data/life/tmp_ep.py" > /dev/null; do sleep 5; done
MEM=5G bin/capped .venv/bin/python -W ignore programs/life/src/eptest.py > $L/end_eptest.log 2>&1
MEM=5G bin/capped .venv/bin/python -W ignore programs/life/src/lasernode.py
echo LASEREND
