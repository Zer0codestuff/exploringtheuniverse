while pgrep -f "bhwide.py fit" > /dev/null; do sleep 20; done
.venv/bin/python -W ignore programs/dynamics/bhvol2.py 4
.venv/bin/python -W ignore programs/dynamics/census_run.py run
