set -e
P=programs/planets/out; S=programs/planets/src
NP=2 .venv/bin/python -W ignore $S/build.py $P/wd_faint.csv $P/trwdf.parquet 2
NP=3 .venv/bin/python -W ignore $S/blind.py $P/trwdf.parquet $P/bwdf.parquet 200
NP=3 .venv/bin/python -W ignore $S/wdinj.py 8 $P/trwd.parquet $P/bwd.parquet $P/trwdf.parquet $P/bwdf.parquet
