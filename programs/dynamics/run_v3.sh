while pgrep -f "bhjoint2.py|dcmock.py|run_dc.sh" > /dev/null; do sleep 20; done
.venv/bin/python -W ignore programs/dynamics/volcensus3.py .45 2
.venv/bin/python -W ignore programs/dynamics/bhprof.py 2 prof top > data/dynamics/bhw/prof.out 2>&1
