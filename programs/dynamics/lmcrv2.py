"""Stars with an SDSS-V velocity: orbit back to the disc of the LMC with free distance. Direct ejection speeds relative to the rotating disc, with the mirror field as false-alarm test."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcsim as L, lmcnew as X
z = pd.read_parquet("data/dynamics/lmc/rv.parquet"); s = L.Sim(dt=1.); g = np.random.default_rng(3); n = 60000; R = []
for r in z.itertuples():
    D = np.exp(g.uniform(np.log(20), np.log(110), n)); e = r.ep; MG = r.phot_g_mean_mag - .2 - 5 * np.log10(D * 100); m = np.interp(-MG, [-1.9, -.2, 1.0, 2.1, 3.6, 4.3], [2, 3, 4, 6, 10, 12]); ok = (MG < 1.9) & (MG > -4.3)      # main-sequence mass at that distance -> lifetime
    x, v = s.gc(np.full(n, r.ra), np.full(n, r.dec), D, r.pmra + g.normal(0, e, n), r.pmdec + g.normal(0, e, n), r.v_rad + g.normal(0, max(r.e_v_rad, 10), n)); d, q = s.back(x, v, sig=.7, pw=-2., lo=60, hi=1200, tmax=400.); w = D**5 / 50**5 * ok * (q[:, 1] < 1.3 * X.life(m)); a, c = d[:, 1] * w, d[:, 0] * w; i = np.argsort(-a)[:max(int((a > 0).sum()), 1)]
    sp = d[:, 2] / np.maximum(d[:, 1], 1e-300); W = a + 1e-300; o = np.argsort(sp); cs = np.cumsum(W[o]) / W.sum(); pc = lambda y, p: y[np.argsort(y)][np.searchsorted(np.cumsum(W[np.argsort(y)]) / W.sum(), p)]; R.append(dict(ldisc=np.log10(a.mean() + 1e-30), lcen=np.log10(c.mean() + 1e-30), v50=pc(sp, .5), v16=pc(sp, .16), v84=pc(sp, .84), D50=pc(D, .5), t50=pc(q[:, 1], .5), nh=(a > 0).sum()))
o = pd.concat([z[["field", "source_id", "ra0", "dec0", "th", "ds", "phot_g_mean_mag", "bp_rp", "vt", "phi", "v_rad", "e_v_rad", "n_visits"]], pd.DataFrame(R)], axis=1); o.to_csv("data/dynamics/lmc/rv2.csv", index=False)
print("stars", o.groupby("field").size().to_dict())
for t in (-13, -12.5, -12, -11.5, -11):
    k = o[o.ldisc > t]; print("log density > %.1f" % t, k.groupby("field").size().to_dict(), "| ejected at 200-300, 300-400, 400-500, > 500:", {F: np.histogram(k.v50[k.field == F], [200, 300, 400, 500, 1500])[0].tolist() for F in ("lmc", "mir")}, "lower bound (16%) above 300:", {F: int((k.v16[k.field == F] > 300).sum()) for F in ("lmc", "mir")})
print(o.ldisc.describe().round(1).to_dict()); k = o[(o.ldisc > -13) & (o.v50 > 280)].sort_values("v50", ascending=False); print(k[["field", "source_id", "th", "phot_g_mean_mag", "vt", "phi", "v_rad", "D50", "t50", "v16", "v50", "v84", "ldisc", "lcen"]].round(2).head(30).to_string())
