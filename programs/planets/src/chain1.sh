while pgrep -f "src/blind.py" >/dev/null; do sleep 15; done
NP=2 .venv/bin/python -W ignore programs/planets/src/vperm.py 100 > programs/planets/out/vperm.log 2>&1
