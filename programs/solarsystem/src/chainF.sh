#!/usr/bin/env bash
cd "$(git rev-parse --show-toplevel)"; P=data/solarsystem/pm; R(){ MEM=3G bin/capped .venv/bin/python -W ignore programs/solarsystem/src/"$@"; }
rm -f $P/chainF.done
R neo.py run 0 2 > $P/neo0.log 2>&1 & R neo.py run 1 2 > $P/neo1.log 2>&1 & wait
R longarc.py run > $P/longarc.log 2>&1 & R a2cons.py run 0 1 > $P/a2cons.log 2>&1 & wait
echo "chainF done" > $P/chainF.done
