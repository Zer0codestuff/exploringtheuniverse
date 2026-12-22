while pgrep -f "planets/src/chainwd.sh" > /dev/null; do sleep 20; done
NP=4 .venv/bin/python -W ignore programs/planets/src/near.py
