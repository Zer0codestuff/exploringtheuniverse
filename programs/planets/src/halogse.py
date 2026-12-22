"""Headline comparison, groups only (no look at any companion): Gaia-Enceladus stars against stars born in the Milky Way at the same metallicity.
Energy in the McMillan (2017) potential, boundary of Belokurov & Kravtsov (2023). -> data/planets/halo/gse.parquet: source_id, E (1e5 km2/s2), Lz3 (1e3 kpc km/s), ecc, grp (gse, insitu, ''), w (in-situ weight that matches metallicity, brightness, distance and mass)"""
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord, CartesianDifferential
from galpy.orbit import Orbit; from galpy.potential.mwpotentials import McMillan17 as pot
g = pd.read_parquet('data/planets/halo/host.parquet').drop_duplicates('source_id'); g = g[g.cls.isin(['halo', 'thick2', 'thin2', 'thick', 'thin']) & g.full.astype(bool) & g.radial_velocity.notna()].reset_index(drop=True); print('full velocities', g.cls.value_counts().to_dict())
s = SkyCoord(ra=g.ra.values * u.deg, dec=g.dec.values * u.deg, distance=1000 / g.parallax.values * u.pc, pm_ra_cosdec=g.pmra.values * u.mas / u.yr, pm_dec=g.pmdec.values * u.mas / u.yr, radial_velocity=g.radial_velocity.values * u.km / u.s)
o = Orbit(s, ro=8.21, vo=233.1, zo=.0208, solarmotion='schoenrich'); g['E'] = o.E(pot=pot, use_physical=True) / 1e5; L = o.L(); sg = np.sign(np.median(L[g.cls == 'thin2', 2])); g['Lz3'] = L[:, 2] * sg / 1e3; g['Lp3'] = np.hypot(L[:, 0], L[:, 1]) / 1e3
g['ecc2'] = o.e(analytic=True, pot=pot, type='staeckel', delta=.4)
g['dE'] = g.E - np.where(g.Lz3 < -.58, -1.3, np.where(g.Lz3 < .58, -1.4 + .3 * g.Lz3 ** 2, -1.325 + .075 * g.Lz3 ** 2)); g.to_parquet('data/planets/halo/gse0.parquet')
# groups: the boundary E = -1.65 is where the share of stars richer than -0.5 falls from 0.20 to 0.08 in this sample
Z = g.feh.between(-1.6, -.7); G = (g.cls == 'halo') & (abs(g.Lz3) < .5) & (g.ecc2 > .8) & (g.E > -1.65); I = (g.Lz3 > .9) & (g.ecc2 < .7) & (g.E < -1.4)
g['grp'] = np.where(G & Z, 'gse', np.where(I & Z, 'insitu', '')); g['w'] = np.where(G & Z, 1., 0.)
print(pd.crosstab(g.cls, g.grp)); print('spare: retrograde', ((g.cls == 'halo') & (g.Lz3 < -.5) & Z).sum(), ' low-energy radial', ((g.cls == 'halo') & (abs(g.Lz3) < .5) & (g.E < -1.65) & Z).sum(), ' GSE box any [Fe/H]', G.sum(), 'without [Fe/H]', (G & g.feh.isna()).sum())
# contamination of the GSE box by stars born here: their metallicity distribution is taken from the rotating halo stars at the same energy (Lz > 0.9), scaled to the stars above -0.5
b = g[G & g.feh.notna()]; r = g[(g.cls == 'halo') & (g.Lz3 > .9) & (g.E > -1.65) & g.feh.notna()]; low = g[(g.cls == 'halo') & (abs(g.Lz3) < .5) & (g.E < -1.65) & g.feh.notna()]
for n, t in (('rotating, same energy', r), ('low-energy radial', low)): k = t.feh.between(-1.6, -.7).sum() / max((t.feh > -.5).sum(), 1); print('template', n, len(t), 'metal-poor per rich %.2f -> contamination of gse %.2f' % (k, k * (b.feh > -.5).sum() / (G & Z).sum()))
m = g[(g.cls == 'halo') & (g.Lz3 < -.9) & (g.ecc2 < .7) & Z]; print('accreted stars in the in-situ box, from the mirror (Lz < -0.9, ecc < 0.7):', len(m), 'of', (I & Z).sum())
# weights: in-situ stars to the gse distribution in [Fe/H], G, log distance, mass (logistic propensity)
from sklearn.linear_model import LogisticRegression; from sklearn.preprocessing import PolynomialFeatures, StandardScaler; from sklearn.pipeline import make_pipeline
q = g.grp.ne(''); X = np.column_stack([g.feh, g.phot_g_mean_mag, np.log(g.parallax), g.M]); ok = q & np.isfinite(X).all(1); p = make_pipeline(StandardScaler(), PolynomialFeatures(2), LogisticRegression(C=1., max_iter=2000)).fit(X[ok], g.grp[ok] == 'gse').predict_proba(X[ok])[:, 1]; w = np.where(g.grp[ok] == 'gse', 1., np.minimum(p / (1 - p), 20)); g.loc[ok, 'w'] = w
for c in ('gse', 'insitu'):
    x = g[g.grp == c]; f = lambda v: [round(float(np.interp(z, np.cumsum(x.w.values[np.argsort(v)]) / x.w.sum(), np.sort(v))), 2) for z in (.16, .5, .84)]; print(c, len(x), 'effective %.0f' % (x.w.sum() ** 2 / (x.w ** 2).sum()), {k: f(x[k].values) for k in ('feh', 'phot_g_mean_mag', 'parallax', 'M')})
g.to_parquet('data/planets/halo/gse.parquet')
