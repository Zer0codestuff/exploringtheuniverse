"""DR4 catalogue orbits of eclipsing binaries whose dark-companion mass is below 120 M_J -> out/dpaceb.csv (with ra, dec, inner period)"""
import sys; sys.path.insert(0, '.'); import numpy as np, pandas as pd; from scipy.optimize import brentq; from gdr4 import tap
d = pd.read_parquet('data/planets/eb/eb_nss.parquet'); d = d[d.solution_type.isin(['Orbital', 'AstroSpectroSB1', 'OrbitalAlternative']) & (d.period > 80) & (d.parallax > 10 * d.parallax_error)].copy(); d['pin'] = 1 / d.frequency
MG = d.g_median + 5 * np.log10(d.parallax) - 10; d['MG'] = MG
d['M'] = np.interp(MG + .4, [1, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14], [2.2, 1.4, 1.15, .95, .8, .7, .62, .54, .42, .22, .12]) * 1.6; f = (d.semi_major_axis / d.parallax) ** 3 / (d.period / 365.25) ** 2
d['m'] = [brentq(lambda m: m ** 3 / (M + m) ** 2 - x, 1e-7, 1e3) * 1047.6 for x, M in zip(f, d.M)]; d = d.sort_values('m'); d.to_parquet('data/planets/eb/ebnss_all.parquet'); d0 = d; d = d[d.m < 150]
s = pd.concat([tap.tap("select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,radial_velocity from gaiadr4.gaia_source where source_id in (%s)" % ','.join(map(str, d.source_id.values[i:i + 1000]))) for i in range(0, len(d), 1000)]); s.to_parquet('data/planets/eb/ebnss_src.parquet')
c = d.merge(s, on='source_id').sort_values('m'); c.to_csv('programs/planets/out/dpaceb.csv', index=False); print(len(d0), len(c), (c.m < 80).sum())
