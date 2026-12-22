while pgrep -f "volext.py" > /dev/null; do sleep 10; done
.venv/bin/python -W ignore programs/dynamics/dcmock.py 2 3000
