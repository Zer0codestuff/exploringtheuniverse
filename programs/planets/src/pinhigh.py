"""TESS check of the inner period for a random bright sample with period ratio above 200 -> out/pinhigh.csv. usage: pinhigh.py nthreads n"""
import sys; sys.path.insert(0, 'programs/planets/src'); import pandas as pd, numpy as np, os
g = pd.read_parquet('data/planets/eb/tiltsel.parquet').drop_duplicates('source_id'); g = g[(g.ratio > 200) & (g.ratio < 1e4) & (g.g_median < 13.6)].sample(frac=1, random_state=3)
r = []
for s in g.source_id[:int(sys.argv[2])]:
    p = f'data/planets/raw/{s}.parquet'
    if os.path.exists(p): q = pd.read_parquet(p, columns=['ra0', 'dec0']); r.append((s, q.ra0.iloc[0], q.dec0.iloc[0]))
r = pd.DataFrame(r, columns=['source_id', 'ra', 'dec']); r.merge(g.drop(columns=['ra', 'dec'], errors='ignore'), on='source_id').to_csv('programs/planets/out/tilt_high.csv', index=False); print(len(r), 'of', len(g))
s = open('programs/planets/src/pincheck.py').read().replace('out/tilt_low.csv', 'out/tilt_high.csv').replace('out/pincheck.csv', 'out/pinhigh.csv'); exec(compile(s, 'pincheck_high', 'exec'))
