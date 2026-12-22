"""Do the outward stars spread around the LMC as runaways from its disc should? Position angle, distance, magnitude and parallax against the fitted model."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcnew as X, lmcsim as L; from scipy.stats import chi2
s = L.Sim(); f = X.Fit(s, n=600000); w, _, _ = f.fit(); o = f.o.merge(pd.read_parquet("data/dynamics/lmc/find.parquet")[["source_id", "parallax", "parallax_error", "teff", "logg", "ruwe"]], on="source_id")
cut = lambda d, v=(240, 600), G=(12.5, 19.5), t=(5, 30): X.inside(d, G)[lambda q: q.v.between(*v) & (np.abs(q.phi) < 20) & q.th.between(*t)]
def model(col, b, **k): return sum(w[i] / f.D[i].sum() * np.histogram(cut(f.near[c], **k)[col], b)[0] for i, c in enumerate(X.CL)) + w[5] / f.S.sum() * np.histogram(cut(f.near["smc"], **k)[col], b)[0]
for nm, k in (("all", {}), ("v 300 to 600", dict(v=(300, 600))), ("G < 18.5", dict(G=(12.5, 18.5))), ("beyond 9 deg", dict(t=(9, 30)))):
    for col, b in (("pa", np.arange(0, 361, 45)), ("th", [5, 6, 7, 8, 10, 14, 20, 30]), ("G", [13, 16, 17, 17.5, 18, 18.5, 19, 19.5])):
        a, m, y = np.histogram(cut(o[o.fld == "lmc"], **k)[col], b)[0], np.histogram(cut(o[o.fld == "mir"], **k)[col], b)[0], model(col, b, **k); mu = y + m + .3; x2 = ((a - mu)**2 / (mu + m + .3)).sum(); print("%-13s %-3s LMC %s mirror %s model %s chi2 %.1f/%d p %.3f" % (nm, col, a, m, y.round(1), x2, len(a), chi2.sf(x2, len(a))))
a, m = cut(o[o.fld == "lmc"]), cut(o[o.fld == "mir"]); print("mean parallax of the outward stars %.4f +- %.4f, mirror %.4f +- %.4f; LMC blue stars -0.030 to -0.040" % tuple(x for d in (a, m) for x in (np.average(d.parallax, weights=d.parallax_error**-2), d.parallax_error.pow(-2).sum()**-.5)))
a.to_csv("data/dynamics/lmc/outward.csv", index=False)
