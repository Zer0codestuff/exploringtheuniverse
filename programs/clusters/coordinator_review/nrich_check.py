"""Independent check of the nitrogen-rich giant split with quantities DR4 publishes itself.

Uses only the star table of the node (labels, not the node's pair detections) and two archive columns that
do not come from our search code: DR4's own binary flag / null ruwe, and the RVS velocity scatter.
"""
import sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
sys.path.insert(0, '.')
from gdr4 import tap

d = pd.read_csv('nodes/nitrogen-rich-giants-two-origins/stars.csv.gz')
out = []
for i in range(0, len(d), 1000):
    ids = ','.join(map(str, d.source_id[i:i + 1000]))
    out.append(tap.tap(f"SELECT source_id, ruwe, rv_renormalised_gof, rv_nb_transits, has_systemic_rv, radial_velocity_error, "
                       f"phot_g_mean_mag, bp_rp, parallax FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"))
g = pd.concat(out)
d = d.merge(g, on='source_id', how='left')
d['mg'] = d.G - 5 * np.log10(d.dist_kpc * 100)
d['astbin'] = (d.ruwe.isna() | (d.ruwe > 1.25)).astype(int)
d["rvvar"] = np.where(d.rv_renormalised_gof.notna() & (d.rv_nb_transits > 4), (d.rv_renormalised_gof > 4).astype(float), np.nan)
ctrl = d[(d.n_rich == 0)]
rng = np.random.default_rng(1)
for cn, sel in (('Ce > 0.3', d.ce_fe > 0.3), ('Ce <= 0.3', d.ce_fe <= 0.3)):
    for samp in ('first', 'other', 'both'):
        s = d[(d.n_rich == 1) & sel]
        if samp != 'both':
            s = s[(s['sample'] == 'first') == (samp == 'first')]
        X = np.c_[ctrl.G / .4, np.log10(ctrl.dist_kpc) / .08, ctrl.feh / .15, ctrl.mg / .5]
        Y = np.c_[s.G / .4, np.log10(s.dist_kpc) / .08, s.feh / .15, s.mg / .5]
        idx = np.argsort(((Y[:, None] - X[None]) ** 2).sum(-1), axis=1)[:, :8]
        for name in ('det', 'astbin', 'rvvar'):
            c = ctrl[name].values[idx]
            n = s[name].dropna()
            k, e = n.sum(), np.nansum(np.nanmean(c, axis=1)[s[name].notna().values])
            print(f'{cn:9s} {samp:5s} {name:6s} {len(n):4d} stars  found {k:4.0f}  matched controls expect {e:5.1f}  ratio {k / e if e else np.nan:.2f}')
        print(f'          mean M_G {s.mg.mean():.2f} controls {ctrl.mg.values[idx].mean():.2f}, G {s.G.mean():.2f} / {ctrl.G.values[idx].mean():.2f}, [Fe/H] {s.feh.mean():.2f} / {ctrl.feh.values[idx].mean():.2f}')

print('\nRVS velocity scatter: other limits, stars with no astrometric pair signal kept and removed')
from scipy.stats import poisson
r = d[d.rv_renormalised_gof.notna() & (d.rv_nb_transits > 4)]
for lim in (2, 3, 4, 6, 8):
    for keep in ('all', 'no astrometric signal'):
        q = r if keep == 'all' else r[(r.det == 0) & (r.astbin == 0)]
        c = q[q.n_rich == 0]
        s = q[(q.n_rich == 1) & (q.ce_fe <= 0.3)]
        F = lambda t: np.c_[t.G / .4, np.log10(t.dist_kpc) / .08, t.feh / .15, t.mg / .5, np.log10(t.rv_nb_transits) / .15]
        idx = np.argsort(((F(s)[:, None] - F(c)[None]) ** 2).sum(-1), axis=1)[:, :8]
        e = (c.rv_renormalised_gof.values[idx] > lim).mean(1).sum()
        k = (s.rv_renormalised_gof > lim).sum()
        print(f'  gof > {lim}  {keep:22s} {len(s):4d} stars found {k:3d} expect {e:5.1f}  P(>= found) {poisson.sf(k - 1, e):.3f}')
