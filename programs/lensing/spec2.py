"""DESI and SDSS spectra of one quasar over each other. usage: spec2.py desi.csv z out.png [sdss.fits]"""
import sys, os, numpy as np, pandas as pd; from astropy.io import fits; import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from scipy.ndimage import gaussian_filter1d as g
D = pd.read_csv(sys.argv[1]); z = float(sys.argv[2]); sm = lambda y, iv, n: g(y * iv, n) / np.maximum(g(iv * 1., n), 1e-12); S = []
for a, d in D.groupby("arm"): S.append((d.wave.values, d.flux.values, d.ivar.values, 4, "C0"))
if len(sys.argv) > 4 and os.path.exists(sys.argv[4]):
    try: s = fits.open(sys.argv[4])[1].data; S.append((10 ** s["loglam"], s["flux"].astype(float), s["ivar"].astype(float), 3, "C1"))
    except Exception as e: print("sdss", e)
f, a = plt.subplots(3, 2, figsize=(16, 11)); a = a.ravel(); L = [None, 1549, 1909, 2799, 3727, 1240]
for q, l in zip(a, L):
    M = []
    for w, y, iv, n, c in S:
        r = w / (1 + z); k = np.ones(len(r), bool) if l is None else np.abs(r - l) < 90
        if k.sum() < 50: continue
        v = sm(y, iv, n * (3 if l is None else 1)); q.plot(r[k], v[k], lw=.7, color=c); M.append(v[k])
    if l: q.axvline(l, c="k", lw=.4)
    if M: M = np.concatenate(M); q.set_ylim(0, np.nanpercentile(M, 99.5) * 1.15)
plt.tight_layout(); plt.savefig(sys.argv[3], dpi=52)
