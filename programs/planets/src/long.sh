for a in "gj371 40000" "gj10840 60000" "gj362 60000" "hd9986 15000"; do set -- $a; .venv/bin/python -W ignore programs/planets/src/final.py $1 $2 > programs/planets/out/final_$1.log 2>&1 & done; wait
