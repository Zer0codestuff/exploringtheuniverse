#!/bin/bash
# finish the volume sample: ids, epochs, fits
cd "$(dirname "$0")/../.."
while pgrep -f "cdnraw.py data/dynamics/vol/ids.parquet" > /dev/null; do sleep 20; done
.venv/bin/python - <<'P'
import pandas as pd, glob
d=pd.concat(pd.read_parquet(f) for f in glob.glob('data/dynamics/vol/vol_*_*.parquet')).drop_duplicates('source_id'); q=d[(d.parallax>10)&(d.parallax/d.parallax_error>10)]; q[['source_id']].to_parquet('data/dynamics/vol/ids2.parquet'); print(len(q),'stars')
P
MEM=5G bin/capped .venv/bin/python programs/dynamics/cdnraw.py data/dynamics/vol/ids2.parquet 4
MEM=5G bin/capped .venv/bin/python programs/dynamics/volfit.py 4
