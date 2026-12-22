while pgrep -f "bhjoint2.py" > /dev/null; do sleep 20; done
.venv/bin/python -W ignore programs/dynamics/bhprof.py 4 prof top > data/dynamics/bhw/prof.out 2>&1
.venv/bin/python -W ignore programs/dynamics/volcensus3.py .45 4
