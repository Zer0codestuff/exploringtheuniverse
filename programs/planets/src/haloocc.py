"""Halo project: groups, detections with the written cuts, light test on the colour-magnitude diagram, rates. usage: haloocc.py [rates]"""
import sys; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd; from scipy.stats import gamma, beta
from sklearn.ensemble import HistGradientBoostingRegressor
O = 'programs/planets/out/'; MJ = 9.5458e-4
def groups(g):
    z, L, e = g.feh, g.Lz, g.ecc; h = g.cls.eq('halo') & g.full.astype(bool); acc = np.full(len(g), '', object); acc[h & (abs(L) < 500) & (e > .8)] = 'GSE'; acc[h & (L < -500)] = 'retro'; acc[h & L.between(1000, 1700) & g.Lp.between(1600, 3200)] = 'Helmi'; acc[(acc != '') & (z > -.6).values] = 'rich'; g['acc'] = acc
    g['fb'] = pd.cut(z, [-9, -1.5, -1, -.5, 9], labels=['<-1.5', '-1.5..-1', '-1..-.5', '>-.5']); g['born'] = np.where(g.cls != 'halo', g.cls, np.where(np.isin(acc, ['GSE', 'retro', 'Helmi']), 'accreted', np.where(h & ((z > -1) | (L > 500)), 'insitu', 'halo?'))); return g
def light(g, bad):
    X = np.column_stack([g.bp_rp, g.feh.fillna(-9), g.cls.map(dict(halo=0, thick=1, thin=2, mpoor=0, thick2=1, thin2=2)), g.v]); k = g.bp_rp.notna() & ~g.index.isin(bad) & ~(g.ruwe > 1.4); f = np.arange(len(g)) % 5; p = np.full(len(g), np.nan)
    for j in range(5): m = HistGradientBoostingRegressor(loss='absolute_error', max_iter=250, min_samples_leaf=25).fit(X[k & (f != j)], g.MG[k & (f != j)]); p[f == j] = m.predict(X[f == j])
    return g.MG - p
def load():
    g = groups(pd.read_parquet('data/planets/halo/host.parquet').drop_duplicates('source_id')).set_index('source_id'); b = pd.read_parquet(O + 'halo_b.parquet'); b = b[b.err.isna()] if 'err' in b else b; b = b.set_index('sid')
    d = g.drop(columns=['M', 'ruwe', 'ecc'], errors='ignore').join(b, how='inner', lsuffix='_h'); d['eccgal'] = g.ecc; d['det'] = (d.S > 22) & (d.S_acc > 15) & (d.lfv < -3) & d.P.between(60, 2500); g['x'] = 0; d['dM'] = light(g, d.index[d.S > 18]).reindex(d.index); d['au'] = (d.M + d.m * MJ) ** (1 / 3) * (d.P / 365.25) ** (2 / 3); return d
def ci(n, N): return np.round([gamma.ppf(p, n + .5) / max(N, 1e-9) * 100 for p in (.16, .5, .84, .95)], 2)
if __name__ == '__main__':
    d = load(); pd.to_pickle(d, O + 'halo_d.pkl'); print('searched', d.groupby(['cls']).size().to_dict(), d.groupby('born').size().to_dict()); print('dM scatter', d.groupby('cls').dM.agg(lambda v: 1.4826 * np.nanmedian(abs(v - np.nanmedian(v)))).round(2).to_dict()); print('expected false', (10 ** d.lfv[~d.det]).clip(0, 1e-3).mean(), 'detections', d.det.groupby(d.cls).sum().to_dict())
    B = [0, 5, 13, 30, 50, 80, 120, 200, 400, 2000]; print(pd.DataFrame({c: np.histogram(d.m[d.det & (d.cls == c)], B)[0] for c in ('halo', 'thick2', 'thin2')}, index=[f'{a}-{b}' for a, b in zip(B[:-1], B[1:])]).to_string())
    c = d[d.det & (d.m < 80) & d.cls.isin(['halo', 'mpoor'])].sort_values('m'); pd.set_option('display.width', 250); print(c[['cls', 'born', 'acc', 'feh', 'fsrc', 'G', 'plx', 'M', 'v', 'eccgal', 'Lz', 'P', 'e', 'inc', 'm', 'S', 'S_acc', 'S_sa', 'lfv', 'S_f0', 'S_f1', 'dM', 'ruwe', 'mpk']].round(2).to_string())
