#!/usr/bin/env bash
# consequences: at most three processes at a time
cd "$(git rev-parse --show-toplevel)"; P=data/solarsystem/pm; R(){ MEM=$1 bin/capped .venv/bin/python -W ignore programs/solarsystem/src/"${@:2}"; }
while pgrep -f 'src/a2cons.py run' >/dev/null; do sleep 5; done
R 3G neo.py run 0 2 > $P/neo0.log 2>&1 & a=$!
while pgrep -f 'src/contrib.py nogaia' >/dev/null; do sleep 5; done
R 5G mknode_stars.py > $P/mknode.log 2>&1
R 3G neo.py run 1 2 > $P/neo1.log 2>&1 & b=$!
while pgrep -f 'src/fetchneo.py' >/dev/null; do sleep 5; done
R 2G longarc.py list > $P/longlist.log 2>&1
wait $a $b
R 3G longarc.py run > $P/longarc.log 2>&1
echo "chainE done" > $P/chainE.done
