"""Blend colour test: ratio of the relative flux increase in BP, RP and OGLE I to that in G, linear flux regression on the G/OGLE point-lens magnification. colour.py ev ..."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import ofit, variants, oall, faint, ephem
def run(ev):
    T = pd.read_parquet(R + "/data/ogle/targets.parquet").set_index("ev"); r = T.loc[ev]; D = variants.data(ev, int(r.source_id)); p = ofit.fit(D, ofit.starts(r.t, r.tE / 365.25, r.u0), 1); x = oall.gphot(int(r.source_id)); v, ra, de, bad = faint.astro(int(r.source_id)); x = x[~x.tid.isin(bad)]; gE, gN = ephem.factors(x.t.values * ephem.YR + ephem.TREF, ra, de); A = np.empty(len(x)); ofit.amp(p["q"], x.t.values.astype(float), gE, gN, A); print(ev, "tE", round(p["tE"] * 365.25, 1), "fs", round(p["fs"], 3))
    for b in ("m", "bp", "rp"):
        f = 10 ** (-.4 * (x[b].values.astype(float) - np.nanmedian(x[b]))); k = np.isfinite(f)
        for i in range(6): X = np.c_[np.ones(k.sum()), A[k] - 1]; c = np.linalg.lstsq(X, f[k], rcond=None)[0]; z = f - c[0] - c[1] * (A - 1); s = 1.4826 * np.nanmedian(np.abs(z[k])); k = np.isfinite(f) & (np.abs(z) < 4 * s)
        C = np.linalg.inv(X.T @ X) * s ** 2; print("  ", b, "fs(band) = %.3f +- %.3f" % (c[1] / c[0], np.sqrt(C[1, 1]) / c[0]), "n", k.sum(), "scatter", round(s, 4))
for e in sys.argv[1:]: run(e)
