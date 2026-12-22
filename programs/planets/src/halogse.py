"""Headline comparison, groups only (no look at any companion): Gaia-Enceladus stars against stars born in the Milky Way at the same metallicity.
Energy in the McMillan (2017) potential, boundary of Belokurov & Kravtsov (2023). -> data/planets/halo/gse.parquet: source_id, E (1e5 km2/s2), Lz3 (1e3 kpc km/s), ecc, grp (gse, insitu, ''), w (in-situ weight that matches metallicity, brightness, distance and mass)"""
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord, CartesianDifferential
from galpy.orbit import Orbit; from galpy.potential.mwpotentials import McMillan17 as pot
g = pd.read_parquet('data/planets/halo/host.parquet').drop_duplicates('source_id'); g = g[g.cls.isin(['halo', 'thick2', 'thin2']) & g.full.astype(bool) & g.radial_velocity.notna()].reset_index(drop=True); print('full velocities', g.cls.value_counts().to_dict())
s = SkyCoord(ra=g.ra.values * u.deg, dec=g.dec.values * u.deg, distance=1000 / g.parallax.values * u.pc, pm_ra_cosdec=g.pmra.values * u.mas / u.yr, pm_dec=g.pmdec.values * u.mas / u.yr, radial_velocity=g.radial_velocity.values * u.km / u.s)
o = Orbit(s, ro=8.21, vo=233.1, zo=.0208, solarmotion='schoenrich'); g['E'] = o.E(pot=pot, use_physical=True) / 1e5; L = o.L(); sg = np.sign(np.median(L[g.cls == 'thin2', 2])); g['Lz3'] = L[:, 2] * sg / 1e3; g['Lp3'] = np.hypot(L[:, 0], L[:, 1]) / 1e3
g['ecc2'] = o.e(analytic=True, pot=pot, type='staeckel', delta=.4)
g['dE'] = g.E - np.where(g.Lz3 < -.58, -1.3, np.where(g.Lz3 < .58, -1.4 + .3 * g.Lz3 ** 2, -1.325 + .075 * g.Lz3 ** 2)); g.to_parquet('data/planets/halo/gse0.parquet')
h = g[g.cls == 'halo']; print('energy', h.E.quantile([.05, .5, .95]).round(2).tolist())
for lo, hi in zip(np.arange(-.3, .5, .1), np.arange(-.2, .6, .1)):
    x = h[h.dE.between(lo, hi) & (abs(h.Lz3) < .5) & h.feh.notna()]; print('|Lz|<0.5, E - boundary %.1f to %.1f: n %4d  share [Fe/H]>-0.6 %.2f  median %.2f' % (lo, hi, len(x), (x.feh > -.6).mean(), x.feh.median()))
