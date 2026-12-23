#!/usr/bin/env bash
# after chainF: recompute the 25 old A2 entries, then star check, columns, targets of the unnumbered designations (one process at a time)
cd "$(git rev-parse --show-toplevel)"; P=data/solarsystem/pm; U=data/solarsystem/unk; R(){ MEM=3G bin/capped .venv/bin/python -W ignore "$@"; }
rm -f $P/chainG.done; until [ -e $P/chainF.done ]; do sleep 5; done
R -c "
import json; f='$P/a2c0.json'; o=json.load(open(f)); print('entries',len(o)); json.dump(o[25:],open(f,'w'))" > $P/chainG.log 2>&1
R programs/solarsystem/src/a2cons.py run 0 1 >> $P/chainG.log 2>&1 &
R programs/solarsystem/src/unk_star.py > $U/star.log 2>&1; wait
echo done > $P/chainG.done
R $U/look3.py > $U/look3.log 2>&1; R programs/solarsystem/src/unk_names.py make > $U/names.log 2>&1
until ! pgrep -f 'unk_match.py run shift' > /dev/null; do sleep 5; done
MEM=6G bin/capped .venv/bin/python programs/solarsystem/src/unk_match.py run unnum .5 > $U/matchu.log 2>&1
echo done > $U/chainG2.done
