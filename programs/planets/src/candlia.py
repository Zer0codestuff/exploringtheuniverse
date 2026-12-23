"""Velocity amplitudes measured by the line integral analysis of the RVS spectra (DR4 table rvs_two_body_orbit, 2612.02782) for all candidates -> data/planets/cand/lia.parquet"""
import sys; sys.path.insert(0, '.'); import pandas as pd; from gdr4 import tap
w = pd.read_parquet('programs/planets/out/candfinal.parquet'); I = [int(s) for s in w.index]; out = []
for i in range(0, len(I), 1000): out.append(tap.tap(f"select * from gaiadr4.rvs_two_body_orbit where source_id in ({','.join(map(str, I[i:i + 1000]))})")); print(i, len(out[-1]), flush=True)
d = pd.concat(out); d.to_parquet('data/planets/cand/lia.parquet'); print(d.shape); print(d.iloc[0].to_string())
