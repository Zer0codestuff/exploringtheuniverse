"""Rule 7 of the red hosts test: Gaia stars within 5 arcsec of every star of data/planets/red/list.parquet (positions and G only) -> data/planets/red/neigh.parquet"""
import sys; sys.path[:0] = ['.']; import numpy as np, pandas as pd, healpy as hp; from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
S = pd.read_parquet('data/planets/red/list.parquet').set_index('source_id')
def cells(r): return hp.query_disc(2 ** 12, hp.ang2vec(r.ra, r.dec, lonlat=True), np.radians(6 / 3600), inclusive=True, nest=True, fact=4)
def ask(d):
    q = ' or '.join('source_id between %d and %d' % (int(c) << 35, (int(c) + 1 << 35) - 1) for r in d.itertuples() for c in cells(r)); x = tap.tap('select source_id as nb, ra, dec, phot_g_mean_mag as g from gaiadr4.gaia_source where ' + q); O = []
    for r in d.itertuples(): k = 3600 * np.hypot((x.ra - r.ra) * np.cos(np.radians(r.dec)), x.dec - r.dec); assert (x.nb == r.Index).any(), r.Index; z = x[(k < 5) & (x.nb != r.Index)].copy(); z['d'] = k[z.index]; z['source_id'] = r.Index; O.append(z)
    return pd.concat(O)
with ThreadPoolExecutor(2) as p: N = pd.concat(list(p.map(ask, [S.iloc[k:k + 60] for k in range(0, len(S), 60)])))
N.to_parquet('data/planets/red/neigh.parquet'); g = N[N.d < 2].drop_duplicates('source_id').source_id.map(S.grp).value_counts(); print('stars with a Gaia star within 2 arcsec:', g.to_dict(), 'REDNB DONE')
