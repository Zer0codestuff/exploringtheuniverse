"""Merge cached archive slices and the 10 pc table -> out/cat.parquet (index source_id: C, G, rv, ra, dec, plx, ruwe, name, mult, mass)"""
import sys; sys.path.insert(0, '.')
import pandas as pd, numpy as np, glob
L = []
for f in glob.glob('data/cache/tap/*.parquet'):
    c = pd.read_parquet(f)
    if {'phot_g_mean_mag', 'nu_eff_used_in_astrometry', 'ipd_gof_harmonic_amplitude', 'tentative_parallax_bias'} <= set(c): L.append(c[(c.parallax > 16) & (c.phot_g_mean_mag < 17.6)])
d = pd.concat(L).drop_duplicates('source_id').set_index('source_id')
cat = pd.DataFrame(dict(C=d.bp_rp, G=d.phot_g_mean_mag, rv=d.radial_velocity, ra=d.ra, dec=d.dec, plx=d.parallax, ruwe=d.ruwe, nu=d.nu_eff_used_in_astrometry, mpk=d.ipd_frac_multi_peak, pbias=d.tentative_parallax_bias))
n = pd.read_parquet('programs/planets/out/nsd.parquet'); n = n[n.model_type == 'lin'].set_index('source_id')
for a, b in dict(name='common_name', mult='multiplicity', mass='mass', rv='rv_spect', C='bp_rp', G='g_mag', ra='ra', dec='dec', plx='parallax').items():
    v = n[b] if b in ('common_name',) else n[b].astype(float)
    cat = cat.reindex(cat.index.union(n.index))
    if a not in cat: cat[a] = v
    else: cat[a] = v.reindex(cat.index).combine_first(cat[a])
MG = cat.G + 5 * np.log10(cat.plx / 100)
q = cat.mass.notna() & (cat.C > 1.7) & (cat.mass < .7); p = np.polyfit(MG[q], np.log10(cat.mass[q]), 4); r = np.log10(cat.mass[q]) - np.polyval(p, MG[q])
k = abs(r) < .08; p = np.polyfit(MG[q][k], np.log10(cat.mass[q][k]), 4); print('mass relation scatter', r[k].std(), MG[q].min(), MG[q].max())
cat['MG'] = MG; cat['mG'] = np.where((cat.C > 1.6) & (MG < 17.2), 10 ** np.polyval(p, np.clip(MG, 7.4, 17.2)), np.nan); cat['mass'] = cat.mass.fillna(cat.mG)
cat.to_parquet('programs/planets/out/cat.parquet'); print(len(cat), (cat.plx > 40).sum())
