#!/usr/bin/env bash
# controls (JPL A2 list, known activity), then forced mass runs, then their normal equations and the ultradense solution
cd "$(git rev-parse --show-toplevel)"; W=programs/solarsystem/src/when_free.sh; P=".venv/bin/python -X faulthandler programs/solarsystem/src"; D=data/solarsystem
while pgrep -f "src/encspec.py" >/dev/null; do sleep 5; done
N=$(python3 -I -c "
import json; d=json.load(open('$D/cat/jplA2.json')); print(' '.join(r[0] for r in d['data'] if r[0].isdigit()), '596 493 62412 6478 3200 3552 2201 118401 2060 60558 944 10199 24 162173 248370 7968 300163 457175 523599')")
$W 4G $D/ctl.log $P/repair.py only data/solarsystem/ctl $N
$W 5G $D/forced.log $P/forced.py 0 1 150
$W 3G $D/forced.log $P/masses.py forced
$W 3G $D/ultra.log $P/ultra.py
