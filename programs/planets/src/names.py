"""Match Gaia ids to CNS5 names, 2MASS K, CARMENES DR1 and HIRES targets by position -> out/names.parquet"""
import re, os, io, numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
O = 'programs/planets/out/'; D = 'data/planets/rv/'
def viz(p):
    T = []; cur = []
    for l in open(p, errors='replace'):
        l = l.rstrip('\n')
        if l.startswith('#') or not l.strip():
            if cur: T.append(cur); cur = []
        else: cur.append(l.split('\t'))
    if cur: T.append(cur)
    return [pd.DataFrame(t[3:], columns=t[0]) if len(t) > 3 else pd.DataFrame() for t in T]
if __name__ == '__main__':
    c = pd.read_parquet(O + 'cat.parquet'); c = c[(c.plx > 16) & c.ra.notna()]; sc = SkyCoord(c.ra.values * u.deg, c.dec.values * u.deg)
    q = [t for t in viz(D + 'cns5.tsv') if len(t) > 1000][0]; q = q.apply(lambda s: s.str.strip()); q['g'] = pd.to_numeric(q.GaiaDR3, errors='coerce').astype('Int64')
    f = lambda k: pd.to_numeric(q[k], errors='coerce').values
    r, d = f('RAJ2000'), f('DEJ2000'); k = np.isfinite(r) & np.isfinite(d); q = q[k]; i, s, _ = SkyCoord(r[k] * u.deg, d[k] * u.deg).match_to_catalog_sky(sc)
    Kc = [x for x in q.columns if x.startswith('K')][0]; o = pd.DataFrame(dict(sid=c.index[i], sep=s.arcsec, gj=('GJ ' + q.GJ + ' ' + q.Comp).values, cns=q.CNS5.values, K=pd.to_numeric(q[Kc], errors='coerce').values, HIP=q.HIP.values)); o = o[o.sep < 8].sort_values('sep').drop_duplicates('sid').set_index('sid')
    print('cns5', len(o), Kc)
    # CARMENES names are J2000 positions; propagate stars to 2000 by nearest within 1.5 arcmin and closest magnitude class (red)
    import glob
    pm = pd.concat([x[['source_id', 'pmra', 'pmdec']] for x in (pd.read_parquet(f) for f in glob.glob('data/cache/tap/*.parquet')) if {'source_id', 'pmra', 'pmdec'} <= set(x.columns)]).dropna().drop_duplicates('source_id').set_index('source_id')
    red = c[(c.C > 1.5) & (c.G < 13.6)].join(pm); print('red', len(red), 'with pm', red.pmra.notna().sum()); red[["pmra", "pmdec", "ra", "dec"]] = red[["pmra", "pmdec", "ra", "dec"]].astype(float); r2 = red.ra - 17.5 * red.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(red.dec)); d2 = red.dec - 17.5 * red.pmdec.fillna(0) / 3.6e6
    fs = sorted(os.listdir(D + 'carm')); L = []                          # names are truncated J2000 positions: 0.1 min in RA, 0.1 deg in Dec
    for f_ in fs:
        x = f_.split('_')[0]; h = int(x[1:3]) * 60 + int(x[3:6]) / 10.; sg = -1 if x[6] == '-' else 1; dd = int(x[7:9]) + int(x[9]) / 10.
        a = (r2 / 15 * 60).values - h; a = (a + 720) % 1440 - 720; b = (d2 * sg).values - dd; ea = np.maximum(np.maximum(-a, a - .1), 0) * 15 * np.cos(np.radians(d2.values)); eb = np.maximum(np.maximum(-b, b - .1), 0) * 60; e = np.hypot(ea, eb)
        for j in np.flatnonzero(e < 1.5): L.append((f_, red.index[j], e[j], red.G.values[j]))
    m = pd.DataFrame(L, columns=['f', 'sid', 'off', 'G']); m['q'] = m.off.round(1); m = m.sort_values(['q', 'G']); am = m[m.groupby('f').f.transform('size') > 1]; print('files', len(fs), 'matched', m.f.nunique(), 'ambiguous', am.f.nunique())
    out = []; uf, us = set(), set()
    for r_ in m.itertuples():
        if r_.f in uf or r_.sid in us: continue
        uf.add(r_.f); us.add(r_.sid); tie = ((m.f == r_.f) & (m.q <= r_.q + .1)).sum() > 1; out.append((r_.f, r_.sid, tie))
    m = pd.DataFrame(out, columns=['carm', 'sid', 'carm_tie']).set_index('sid'); print('final', len(m), 'ties', m.carm_tie.sum())
    o = o.join(m, how='outer'); o.to_parquet(O + 'names.parquet'); print(len(o), o.carm.notna().sum())
