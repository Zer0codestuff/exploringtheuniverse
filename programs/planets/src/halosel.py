"""Halo, thick and thin samples from data/planets/halo/pool.parquet, with the cuts fixed in LOG.md before any orbit was looked at. -> data/planets/halo/sel.parquet, programs/planets/out/halo_ids.csv"""
import sys, warnings, numpy as np, pandas as pd; warnings.filterwarnings('ignore'); sys.path.insert(0, '.'); from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
import astropy.units as u; from astropy.coordinates import SkyCoord; D = 'data/planets/halo/'; A = 4.740470463
g = pd.read_parquet(D + 'pool.parquet').drop_duplicates('source_id').reset_index(drop=True); print('pool', len(g)); g['MG'] = g.phot_g_mean_mag + 5 * np.log10(g.parallax) - 10; br = g.bp_rp.fillna(1.)
k = (g.phot_g_mean_mag > 6) & (g.MG < 9.5 + 3.2 * br) & ~((g.MG < 3.5) & (br > .95)) & (g.astrometric_matched_transits >= 30); g = g[k].reset_index(drop=True); print('after white dwarf, giant and transit cuts', len(g))
rvok = np.isfinite(g.radial_velocity) & (g.radial_velocity_error < 10) & (g.rv_nb_transits >= 5)
def uvw(d, rv):
    c = SkyCoord(ra=d.ra.values * u.deg, dec=d.dec.values * u.deg, distance=(1000 / d.parallax.values) * u.pc, pm_ra_cosdec=d.pmra.values * u.mas / u.yr, pm_dec=d.pmdec.values * u.mas / u.yr, radial_velocity=rv * u.km / u.s).galactic; v = c.velocity.d_xyz.to_value(u.km / u.s); return v + np.array([11.1, 12.24, 7.25])[:, None], c
v0, c = uvw(g, np.where(rvok, g.radial_velocity.fillna(0), 0.)); l, b = c.l.rad, c.b.rad; r_ = np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]); vt = v0 - (v0 * r_).sum(0) * r_          # tangential part relative to the LSR
g['vtan'] = np.sqrt((vt ** 2).sum(0)); g['vtot'] = np.where(rvok, np.sqrt((v0 ** 2).sum(0)), np.nan); weak = rvok & (g.vtan < 150) & (g.vtot > 150) & ~((g.radial_velocity_error < 3) & (g.phot_g_mean_mag < 14.5)); print('fast only by an unsafe radial velocity', weak.sum()); g.loc[weak, 'vtot'] = np.nan; g['U'], g['V'], g['W'] = v0; g['v'] = g.vtot.fillna(g.vtan); g['full'] = g.vtot.notna()
f = g[(g.v > 85)].copy()
from galpy.orbit import Orbit; from galpy.potential import MWPotential2014 as pot; q = f[f.full & (f.v > 140)]; s_ = SkyCoord(ra=q.ra.values * u.deg, dec=q.dec.values * u.deg, distance=1000 / q.parallax.values * u.pc, pm_ra_cosdec=q.pmra.values * u.mas / u.yr, pm_dec=q.pmdec.values * u.mas / u.yr, radial_velocity=q.radial_velocity.values * u.km / u.s)
o = Orbit(s_, ro=8.178, vo=232.8, zo=.0208, solarmotion='schoenrich'); L = o.L(); sg = np.sign(np.median(L[:, 2])); f.loc[q.index, 'Lz'] = L[:, 2] * sg; f.loc[q.index, 'Lp'] = np.hypot(L[:, 0], L[:, 1]); f.loc[q.index, 'ecc'] = o.e(analytic=True, type='staeckel', pot=pot, delta=.45); f.loc[q.index, 'zmax'] = o.zmax(analytic=True, type='staeckel', pot=pot, delta=.45)
H = (f.v > 200) | (f.full & (f.v > 150) & ((f.Lz < 0) | (f.ecc > .8))); T = f.v.between(90, 150) & ~H; f['cls'] = np.where(H, 'halo', np.where(T, 'thick', '')); print(f.cls.value_counts().to_dict(), 'halo with full velocity', (H & f.full).sum())
h = f[H].copy(); pool2 = f[T]; pool3 = g[g.v < 50]; ft = lambda x: np.column_stack([x.phot_g_mean_mag / .25, np.log10(x.parallax) / .05, x.astrometric_matched_transits / 8, x.bp_rp.fillna(1.) / .3]); from scipy.spatial import cKDTree; out = [h.assign(match=h.source_id)]
for nm, P in (('thick', pool2), ('thin', pool3)):
    t = cKDTree(ft(P)); d, i = t.query(ft(h), k=60); used = set(); R = []
    for a in np.argsort(-d[:, 0]):
        for z, j in zip(d[a], i[a]):
            if j not in used: used.add(j); R.append((h.index[a], j, z)); break
    R = pd.DataFrame(R, columns=['h', 'j', 'dist']); x = P.iloc[R.j].copy(); x['cls'], x['match'], x['mdist'] = nm, h.source_id.loc[R.h].values, R.dist.values; out.append(x); print(nm, len(x), 'median match distance', round(R.dist.median(), 2), 'bad (> 3)', (R.dist > 3).sum())
mp = g[(g.mh < -1) & ~g.source_id.isin(h.source_id)].copy(); mp['cls'] = 'mpoor'; mp['match'] = mp.source_id; print('metal-poor (gaia_source.mh < -1) outside the halo cut', len(mp)); out.append(mp)      # to be confirmed by xgboost < -1
s = pd.concat(out, ignore_index=True); print(s.groupby('cls')[['phot_g_mean_mag', 'parallax', 'bp_rp', 'MG', 'astrometric_matched_transits', 'mh']].median().round(2))
ids = s.source_id.unique(); print('unique', len(ids))
def many(tab, cols, n=1500):
    def one(i):
        for _ in range(5):
            try: return tap.tap(f"select {cols} from {tab} where source_id in ({','.join(map(str, ids[i:i + n]))})")
            except Exception as e: err = e
        print('FAIL', tab, i, str(err)[:80]); return None
    with ThreadPoolExecutor(3) as ex: return pd.concat([x for x in ex.map(one, range(0, len(ids), n)) if x is not None])
x = many('external.xgboost_table1', 'source_id,mh_xgboost,teff_xgboost,logg_xgboost'); r = many('gaiadr4.ap_rvs', 'source_id,mh_gspspec_calib,mh_gspspec_lower,mh_gspspec_upper,alphafe_gspspec_calib,teff_gspspec,logg_gspspec')
s = s.merge(x.drop_duplicates('source_id'), on='source_id', how='left').merge(r.drop_duplicates('source_id'), on='source_id', how='left'); s.to_parquet(D + 'sel.parquet'); pd.DataFrame(dict(source_id=ids)).to_csv('programs/planets/out/halo_ids.csv', index=False)
print('metallicity available: xgboost %.2f, gspspec %.2f, gaia_source %.2f' % tuple(s[c_].notna().mean() for c_ in ('mh_xgboost', 'mh_gspspec_calib', 'mh')))
