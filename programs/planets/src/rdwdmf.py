"""Mass function of single white dwarfs at 62 to 80 pc (photometric masses, Montreal DA tables, 6,000 to 25,000 K) -> data/planets/hv/wdmf.csv"""
import sys; sys.path[:0] = ['.']; import numpy as np, pandas as pd; from gdr4 import tap; from scipy.interpolate import LinearNDInterpolator; D = 'data/dynamics/cool/t/'; P = []
for m in '0.20 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95 1.00 1.05 1.10 1.15 1.20 1.25 1.30 1.334'.split():
    n = 0
    for l in open(D + f'Table_Mass_{m}'):
        n += 'Teff' in l
        try: v = [float(x) for x in l.split()]
        except ValueError: continue
        if len(v) > 40 and n == 1: P.append((float(m), v[0], v[37], v[38] - v[39], v[48] / 1e9))
P = np.array(P); f = LinearNDInterpolator(P[:, [2, 3]] * [1, 3], P[:, [0, 1, 4]])
g = pd.concat([tap.tap_async(f"select source_id,parallax,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,phot_bp_mean_flux_over_error,phot_rp_mean_flux_over_error,ruwe from gaiadr4.gaia_source where parallax between {a} and {b} and phot_g_mean_mag+5*log10(parallax)-10 > 10 and phot_bp_mean_mag-phot_rp_mean_mag<0.9 and phot_g_mean_mag+5*log10(parallax)-10 > 9.2+3.0*(phot_bp_mean_mag-phot_rp_mean_mag) and parallax_over_error>20") for a, b in ((12.5, 16),)]); q = f(np.c_[g.phot_g_mean_mag + 5 * np.log10(g.parallax) - 10, 3 * (g.phot_bp_mean_mag - g.phot_rp_mean_mag)]); g['m'], g['T'], g['age'] = q.T; g = g[g.m.notna() & (g.phot_bp_mean_flux_over_error > 15) & (g.phot_rp_mean_flux_over_error > 15) & (g.ruwe < 1.4)]; k = g['T'].between(6000, 25000); g[k][['source_id', 'm', 'T', 'age']].to_csv('data/planets/hv/wdmf.csv', index=False); h = g.m[k]; print(len(g), k.sum(), h.describe().round(2).to_dict()); print({x: round(float(((h > x[0]) & (h < x[1])).mean()), 4) for x in ((.5, .7), (.7, .85), (.85, .95), (.95, 1.05), (1.05, 1.15), (1.15, 1.25), (1.25, 1.4), (.85, 1.45))})
