"""Unified nightly RV set (CARMENES DR1, HARPS RVBank v2, HIRES Butler+2017, DACE) for the 25 pc sample -> out/rvset.parquet (sid, t, rv, e, ins, crx, dlw, ha)"""
import sys, glob, os; sys.path.insert(0, 'programs/planets/src'); from joint import *
from astropy.coordinates import SkyCoord; import astropy.units as u
def load(): return pd.read_parquet(O + 'rvset.parquet')
def get(R, sid, nmin=6):
    v = R[R.sid == sid]; return clean_rv(v[['t', 'rv', 'e', 'ins']], nmin=nmin) if len(v) else None
if __name__ == '__main__':
    T = lambda b: (b - 2457936.875) / 365.25; tr = pd.read_parquet(O + 'tr25f.parquet', columns=['sid']); S = tr.sid.unique(); c = pd.read_parquet(O + 'cat.parquet'); c = c.loc[c.index.intersection(S)]; nm = pd.read_parquet(O + 'names.parquet')
    pm = pd.concat([x[['source_id', 'pmra', 'pmdec']] for x in (pd.read_parquet(f) for f in glob.glob('data/cache/tap/*.parquet')) if {'source_id', 'pmra', 'pmdec'} <= set(x.columns)]).dropna().drop_duplicates('source_id').set_index('source_id').astype(float)
    c = c.drop(columns=[k for k in ('pmra', 'pmdec') if k in c]).join(pm); c['d0'] = c.dec - 17.5 * c.pmdec.fillna(0) / 3.6e6; c['r0'] = c.ra - 17.5 * c.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(c.dec.astype(float))); print('no pm', c.pmra.isna().sum())
    sc = SkyCoord(c.r0.values.astype(float) * u.deg, c.d0.values.astype(float) * u.deg); L = []
    h = pd.read_csv('data/planets/rv/harps/x/HARPS_RVBank_ver02.csv', usecols=['target', 'ra', 'dec', 'BJD', 'RV_mlc_nzp', 'e_RV_mlc_nzp', 'CRX', 'dLW', 'Halpha', 'f_RV'], low_memory=False)
    g = h.groupby('target')[['ra', 'dec']].median(); g = g[(g.dec.abs() <= 90) & (g.ra >= 0)]; i, s, _ = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg).match_to_catalog_sky(sc); g['sid'] = c.index[i]; g['sep'] = s.arcsec; g = g[g.sep < 15]; print('HARPS targets matched', len(g), g.sid.nunique(), 'median sep', g.sep.median()); g.to_csv(O + 'harps_match.csv')
    h = h[h.target.isin(g.index) & (h.f_RV.isin([0, 32, 64])) & (h.e_RV_mlc_nzp > 0) & (h.e_RV_mlc_nzp < 15) & (h.RV_mlc_nzp.abs() < 1e5)]; h['ins'] = np.where(h.BJD < 2457163, 'HpreA', 'HpostA')
    L.append(pd.DataFrame(dict(sid=h.target.map(g.sid), t=T(h.BJD), rv=h.RV_mlc_nzp, e=h.e_RV_mlc_nzp, ins=h.ins + ':' + h.target, crx=h.CRX, dlw=h.dLW, ha=h.Halpha)))
    for s, f in nm.carm.dropna().items():
        if s not in c.index: continue
        d = pd.read_csv('data/planets/rv/carm/' + f, usecols=['BJD', 'AVC', 'E_AVC', 'CRX', 'DLW', 'HALPHA'], on_bad_lines='skip'); d = d[np.isfinite(d.AVC) & (d.E_AVC < 15)]; L.append(pd.DataFrame(dict(sid=s, t=T(d.BJD), rv=d.AVC, e=d.E_AVC, ins='CARM', crx=d.CRX, dlw=d.DLW, ha=d.HALPHA)))
    R = pd.concat(L, ignore_index=True).drop_duplicates(['sid', 't', 'ins']); R.to_parquet(O + 'rvset.parquet'); k = R.groupby('sid').t.agg(['size', 'min', 'max']); print('stars', len(k), 'with >10', (k['size'] > 10).sum())
    b = pd.read_parquet(O + 'b25k.parquet').set_index('sid'); x = b[(b.lfap < -2) & (b.rms1 < 1.8 * b.se)].join(k, how='inner'); x['ins'] = R.groupby('sid').ins.agg(lambda a: ','.join(sorted(set(q.split(':')[0] for q in a)))); print(x.sort_values('lfap')[['gj', 'plx', 'S', 'lfap', 'S_acc', 'P0', 'a', 'm', 'known', 'size', 'min', 'max', 'ins']].round(2).to_string())
