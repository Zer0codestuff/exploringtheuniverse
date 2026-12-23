bin/capped .venv/bin/python programs/planets/src/candget_win.py bd3 > programs/planets/out/bdwin3_get.log 2>&1 &
sleep 100
CLIST=win_bd3 OUT=bdshare3.csv NP=2 MEM=7G bin/capped .venv/bin/python -W ignore programs/planets/src/bdshare.py fit > programs/planets/out/bdshare3.txt 2>&1
N=3 MEM=2G bin/capped .venv/bin/python -W ignore programs/planets/src/bdjudge.py > programs/planets/out/bdjudge3.txt 2>&1
echo BD3DONE
