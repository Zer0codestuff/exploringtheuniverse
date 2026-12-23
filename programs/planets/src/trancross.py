"""Hosts of transiting planets and candidates (NASA archive, KOI, K2, TOI) against every DR4 orbit. Tables only. -> data/planets/tran/match.parquet, out/trancross.csv"""
import io, os, sys, requests, numpy as np, pandas as pd, pyarrow.parquet as pq; from scipy.spatial import cKDTree; D, O, B = 'data/planets/tran/', 'programs/planets/out/', 'data/planets/eb/'
def nasa(n, q):
    f = D + n + '.csv'
    if not os.path.exists(f): r = requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync', params=dict(query=q, format='csv'), timeout=300); open(f, 'w').write(r.text)
    return pd.read_csv(f)
k = nasa('koi', "select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,ra,dec,koi_period,koi_prad,koi_impact,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec,koi_fpflag_nt from cumulative"); k2 = nasa('k2', "select pl_name,hostname,disposition,ra,dec,pl_orbper,pl_rade from k2pandc where default_flag=1"); t = pd.read_parquet(B + 'toi.parquet'); c = pd.read_parquet(B + 'nasa_tran.parquet'); print(len(k), len(k2), len(t), len(c))
S = pd.concat([pd.DataFrame(dict(src='conf', name=c.hostname, disp='CONFIRMED', ra=c.ra, dec=c.dec, Pin=c.pl_orbper, rad=c.pl_rade)), pd.DataFrame(dict(src='koi', name=k.kepoi_name.str[:6], disp=k.koi_disposition, ra=k.ra, dec=k.dec, Pin=k.koi_period, rad=k.koi_prad)), pd.DataFrame(dict(src='k2', name=k2.hostname, disp=k2.disposition, ra=k2.ra, dec=k2.dec, Pin=k2.pl_orbper, rad=k2.pl_rade)), pd.DataFrame(dict(src='toi', name=t.tid.astype(str), disp=t.tfopwg_disp, ra=t.ra, dec=t.dec, Pin=t.pl_orbper, rad=t.pl_rade))], ignore_index=True); S = S[S.ra.notna()].reset_index(drop=True); xyz = lambda r, d: np.column_stack([np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]); T = cKDTree(xyz(S.ra.values, S.dec.values)); M = []; C = 'source_id solution_type significance ra dec parallax parallax_error pmra pmdec period period_error eccentricity inclination inclination_error pos_ascending_node semi_major_axis semi_major_axis_error'.split()
for f in ('NssTwoBodyOrbit', 'NssTwoBodyOrbitSupp', 'NssMultipleOrbits', 'NssMultipleOrbitsSupp'):
    P = pq.ParquetFile(B + f + '.parquet'); cc = [x for x in C if x in P.schema_arrow.names]
    for b in P.iter_batches(batch_size=300000, columns=cc):
        d = b.to_pandas(); d = d[d.semi_major_axis.notna()] if 'semi_major_axis' in d else d
        if not len(d): continue
        cd = np.cos(np.radians(d.dec)); best = np.full(len(d), 9.); idx = np.zeros(len(d), int)
        for yr in (-17.5, -1.5): s, i = T.query(xyz(d.ra + d.pmra.fillna(0) * yr / 3.6e6 / cd, d.dec + d.pmdec.fillna(0) * yr / 3.6e6)); s = np.degrees(s) * 3600; q = s < best; best[q], idx[q] = s[q], i[q]
        q = best < 2.; M.append(d[q].assign(tab=f, sep=best[q], xi=S.iloc[idx[q]].index.values))
M = pd.concat(M, ignore_index=True); M = M.join(S.rename(columns=dict(ra='ra0', dec='dec0')), on='xi'); M.to_parquet(D + 'match.parquet'); print('orbit rows', len(M), 'stars', M.source_id.nunique()); print(M.groupby(['src', 'disp']).source_id.nunique().to_string())
