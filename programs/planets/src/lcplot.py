"""phase-folded TESS light curves. usage: lcplot.py out.png sid:P[:t0] ..."""
import sys; sys.path.insert(0, 'programs/planets/src'); import etv, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
A = sys.argv[2:]; fig, ax = plt.subplots(len(A), 2, figsize=(13, 2.7 * len(A)), squeeze=False, width_ratios=[2, 1]); e = pd.read_parquet('data/planets/eb/ebsel.parquet').drop_duplicates('source_id').set_index('source_id')
for i, a in enumerate(A):
    s, P = a.split(':')[:2]; s, P = int(s), float(P); d = etv.lcs(s, e.ra[s], e.dec[s]); y = []
    for _, g in d.groupby('sec'):
        g = g.sort_values('t'); n = max(int(1.2 / np.median(np.diff(g.t))) | 1, 5); f = g.f / median_filter(g.f.values, n if P > 1 else 9 * n, mode='nearest'); m = 1.4826 * np.median(abs(f - 1)); y.append(g.assign(f=f)[f < 1 + 5 * m])
    d = pd.concat(y); ph = (d.t / P) % 1; b = np.linspace(0, 1, 401); k = np.digitize(ph, b); v = d.f.groupby(k.astype(int)).median(); x0 = b[v.idxmin() - 1]; ph = (ph - x0 + .25) % 1 - .25
    ax[i, 0].plot(ph, d.f, 'k,', alpha=.4); b = np.linspace(-.25, .75, 501); k = np.digitize(ph, b); v = d.f.groupby(np.asarray(k)).median(); ax[i, 0].plot(b[v.index - 1] + .001, v, 'r-', lw=.8); r = 1 - v.min(); ax[i, 0].set_ylim(1 - 1.4 * r, 1 + .6 * r); ax[i, 0].set_title(f'{s} P={P} G={e.phot_g_mean_mag[s]:.1f} sectors {d.sec.nunique()} depth {r:.4f}', fontsize=8)
    w = abs(ph) < .04; ax[i, 1].scatter(ph[w] * P * 24, d.f[w], c=d.t[w], s=2); ax[i, 1].set_ylim(1 - 1.4 * r, 1 + .6 * r); ax[i, 1].set_xlabel('hours')
plt.tight_layout(); plt.savefig(sys.argv[1], dpi=80)
