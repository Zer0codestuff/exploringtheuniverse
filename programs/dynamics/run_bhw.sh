set -x
.venv/bin/python -W ignore programs/dynamics/bhwide.py fetch 4
.venv/bin/python -W ignore programs/dynamics/bhwide.py fit 4
.venv/bin/python -W ignore programs/dynamics/tiorb.py 4
