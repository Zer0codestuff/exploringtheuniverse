"""Slow pull of a wide companion (the Stein 2051 B trap): stars of the same distance and motion around every planet that passes, in Gaia DR4 and the Washington Double Star catalogue, the largest acceleration they can cause and the leftover acceleration in my own fit. -> out/cand_comp.csv"""
import sys; sys.path.insert(0, '.'); import numpy as np, pandas as pd; from gdr4 import tap; O = 'programs/planets/out/'; w = pd.read_parquet(O + 'candfinal.parquet'); s = w[(w.verdict == 'single') & (w.orbit_ok == 'yes') & (w.mp < 13)]; R = []
for i in range(0, len(s), 40):                                      # field stars within 60 arcsec, few cones per query
    g = s.iloc[i:i + 40]; c = ' or '.join(f"1=contains(point('ICRS',ra,dec),circle('ICRS',{r.ra:.7f},{r.dec:.7f},{60 / 3600:.6f}))" for r in g.itertuples()); d = tap.tap(f"select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag from gaiadr4.gaia_source where {c}")
    for r in g.itertuples():
        q = d[(d.source_id != r.Index)].copy(); q['sep'] = np.hypot((q.ra - r.ra) * np.cos(np.radians(r.dec)), q.dec - r.dec) * 3600; q = q[q.sep < 60]; q['host'] = r.Index; q['hplx'] = r.parallax; q['hG'] = r.phot_g_mean_mag; q['m1'] = r.m1; R.append(q)
    print(i, sum(map(len, R)), flush=True)
R = pd.concat(R); R.to_parquet('data/planets/cand/field60.parquet'); print('field stars', len(R), 'within 2 arcsec', (R.sep < 2).sum(), 'no parallax', R.parallax.isna().sum())
