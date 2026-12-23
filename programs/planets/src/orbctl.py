"""Repaired controls (after the look): SB1 with the published velocity amplitude; known velocity companions by period agreement."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *
from scipy.spatial import cKDTree
s = w[(w.cls == 'SB1') & w.m2.between(5, 150) & (w.semi_amplitude_primary > 0)].copy(); q = s.semi_amplitude_primary / s.K; print('SB1 published K / K from the photocentre: median %.2f' % q.median()); s['A'] *= q ** 2; s['B'] *= q; s['es'] = np.sqrt(s.A); s2 = s.copy(); N0 = N
row('SB1 predicted with published K', s, nul=False)
e = pd.read_csv('data/planets/cand/art/eu.csv', low_memory=False); e = e[e.detection_type.astype(str).str.contains('Radial') & e.ra.notna() & (e.orbital_period > 0)]; u = lambda x, y: np.column_stack([np.cos(np.radians(y)) * np.cos(np.radians(x)), np.cos(np.radians(y)) * np.sin(np.radians(x)), np.sin(np.radians(y))]); T = cKDTree(u(w.ra.values, w.dec.values)); h = T.query_ball_point(u(e.ra.values, e.dec.values), 20 / 206265); best = {}
for k, l in enumerate(h):
    for j in l: d = abs(np.log(w.period.values[j] / e.orbital_period.values[k])); best[j] = min(best.get(j, (9, ''))[0], d), e.name.values[k] if d <= best.get(j, (9, ''))[0] else best[j][1]
b = pd.Series({w.index[j]: v[0] for j, v in best.items()}); w['dp'] = b
for lab, m in (('within 10%', w.dp < .1), ('within 25%', w.dp < .223), ('off by more than 25%', w.dp > .223)): row('known velocity companion, period ' + lab, w[m])
z = w[(w.dp < .223) & (w.es > 1) & (w.f < 9)].copy(); z['name'] = [best[j][1] for j in np.flatnonzero((w.dp < .223) & (w.es > 1) & (w.f < 9))]; ee = e.drop_duplicates('name').set_index('name'); z['Klit'] = ee.k.reindex(z.name).values / 1000; z['msini'] = ee.mass_sini.reindex(z.name).values; z['Plit'] = ee.orbital_period.reindex(z.name).values
z['q'] = z.Klit / z.K; print(z.sort_values('es')[['name', 'cls', 'gold', 'period', 'Plit', 'eccentricity', 'sig', 'm2', 'msini', 'K', 'Klit', 'q', 'nv', 'es', 'lam', 'f', 'grvs_mag']].round(2).to_string()); v = z[(z.q > 0) & (z.es < 10)]; print('literature K / predicted K: median %.2f; weighted as the stack %.2f' % (v.q.median(), np.average(v.q.clip(upper=3), weights=v.A)))
