"""Round 9b: do the listed DESI errors describe the scatter? Published GD-1 table against DESI DR1; repeats of similar stars between programmes."""
import numpy as np, pandas as pd
from scipy.optimize import minimize
d = pd.read_parquet("data/clusters/r10/desi/dr1.parquet"); s = pd.read_parquet("data/clusters/r10/stars.parquet"); d["pp"] = d.SURVEY + "/" + d.PROGRAM
m = s.merge(d, left_on="SOURCE_ID", right_on="REF_ID"); m["dv"] = m.V_LOS - m.VRAD; m["de"] = m.V_ERR - m.VRAD_ERR; print("GD-1 stars in DR1:", m.SOURCE_ID.nunique(), "rows", len(m)); q = m[m.PRIMARY]
same = q[np.abs(q.dv) < .02]; print("primary rows", len(q), "identical velocity", len(same), "| listed error minus DR1 error for these: median %.4f, 16 to 84 percent %.4f %.4f" % (same.de.median(), *same.de.quantile([.16, .84]))); print("all: error difference", q.de.describe().round(3).to_dict()); print(q.pp.value_counts().to_dict())
def fit(z, e2, lab):
    def f(p): f0, fb, sb, a = np.exp(p[0]), 1 / (1 + np.exp(-p[1])), np.exp(p[2]), np.exp(p[3]); S = np.sqrt(a * a * e2 + 2 * f0**2); g = lambda S: np.exp(-.5 * (z / S)**2) / S / 2.5066; return -np.log(.995 * ((1 - fb) * g(S) + fb * g(np.hypot(S, sb * 1.414))) + .005 / 400).sum() + .5 * ((p[2] - 2) / .7)**2 + .5 * (p[3] / .3)**2
    r = min((minimize(f, [l, -2, 2, 0], method="Nelder-Mead", options=dict(maxiter=5000, maxfev=5000)) for l in (-1, .5)), key=lambda r: r.fun); p = r.x; print("%-46s n %6d median error %.2f, robust pull %.2f | floor %.2f km/s, scale %.2f, pairs %.3f of %.1f km/s" % (lab, len(z), np.median(np.sqrt(e2 / 2)), 1.4826 * np.median(np.abs(z) / np.sqrt(e2)), np.exp(p[0]), np.exp(p[3]), 1 / (1 + np.exp(-p[1])), np.exp(p[2])))
c = d[(d.REF_ID > 0) & d.FEH.between(-3.5, -1.5) & (d.LOGG > 3.3) & d.TEFF.between(5200, 7000)]; print("similar stars (metal-poor, turn-off and main sequence):", len(c))
for A, B in (("main/bright", "main/dark"), ("main/bright", "main/backup"), ("main/dark", "main/backup"), ("sv3/bright", "main/bright"), ("sv1/other", "main/bright"), ("sv3/dark", "sv3/bright")):
    x = c[c.pp == A].drop_duplicates("REF_ID").merge(c[c.pp == B].drop_duplicates("REF_ID"), on="REF_ID"); z = (x.VRAD_x - x.VRAD_y).values; e2 = (x.VRAD_ERR_x**2 + x.VRAD_ERR_y**2).values
    if len(x) < 60: print(A, B, len(x)); continue
    z = z - np.median(z); fit(z, e2, A + " with " + B)
    for lo, hi in ((0, 2), (2, 4), (4, 10)):
        k = (np.sqrt(e2 / 2) >= lo) & (np.sqrt(e2 / 2) < hi)
        if k.sum() > 60: fit(z[k], e2[k], "   mean error %d to %d" % (lo, hi))
