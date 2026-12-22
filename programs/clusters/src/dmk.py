"""Error inflation k measured on the cluster itself: at the same radius bright and faint giants must have the same true dispersion. sigma(r) = s (r / 2 rhm)^-a, k common, G bins; outliers above 4.5 sigma dropped."""
import sys, numpy as np; sys.path[:0] = ["programs/clusters/src"]; import dmprof as M; from scipy.optimize import minimize
for n in sys.argv[1].split(","):
    d, q = M.load(n, 18.); x = d[d.r.between(1.2 * q.rhm, 5 * q.rhm)]; x = x[np.hypot(x.vr, x.vt) < 4 * np.hypot(q.sig0 * .7, np.hypot(x.er, x.et))]; l = np.log(x.r.values / 2 / q.rhm); mt = np.poly1d(np.polyfit(l, x.vt, 1))(l)
    def nl(p):
        s2 = np.exp(2 * p[0] - 2 * p[1] * l); o = 0
        for v, e in ((x.vr.values, x.er.values), (x.vt.values - mt, x.et.values)): V = s2 + (p[2] * e) ** 2; o += .5 * (np.log(V) + v ** 2 / V).sum()
        return o
    g = np.arange(.6, 2.6, .05); L = np.array([minimize(lambda p: nl([*p, k]), [np.log(q.sig0 * .6), .4], method="Nelder-Mead").fun for k in g]); ok = g[L < L.min() + .5]; print(f"{n} stars {len(x)} median error {np.hypot(x.er, x.et).median()/1.414:.2f} km/s  k = {g[L.argmin()]:.2f} ({ok[0]:.2f} to {ok[-1]:.2f})", flush=True)
