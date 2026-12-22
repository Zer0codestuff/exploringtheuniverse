#!/usr/bin/env bash
# remaining impossible densities of SiMDA: encounters, forced fits, masses
cd "$(git rev-parse --show-toplevel)"; export SPECSET=2; S=programs/solarsystem/src
MEM=5G bin/capped .venv/bin/python $S/encspec.py $(seq 0 19) && MEM=7G bin/capped .venv/bin/python -X faulthandler $S/forced.py 0 1 150 && MEM=5G bin/capped .venv/bin/python $S/masses.py forced2
