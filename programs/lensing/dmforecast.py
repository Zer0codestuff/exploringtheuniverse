"""Are the dark matter particles of the halo compact objects? Expected number of stars (G < 16 store, 77.3 million) whose raw epochs feel a dark lens, for a halo made only of objects of one mass M.
dmforecast.py nfiles nstars seed -> data/lensing/dm_fc_<seed>.parquet, table.
Stars: random real stars with their own distance (1/parallax, at most 10 kpc), proper motion, visit times, angles, errors scaled to the star's own straight-line fit. Lenses: local density 0.0104 Msun/pc^3, cored isothermal halo (core 5 kpc), at rest on average, 155 km/s per axis, seen from the moving Sun. The lens lies at a random place of the sky plane at mid mission (log-uniform radius, weighted), and moves straight plus its relative parallax. No limit on the impact parameter.
Signal to noise of the shift after removing: 5 parameters (sn5), acceleration too (sn7), jerk too (sn9). peak = smallest separation in Einstein radii during the mission; dm = brightening there (mag)."""
import os, sys, time, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, scan, chan_a; from scan import qr; from numba import njit
from astropy.coordinates import SkyCoord
MS = np.array([1., 3., 10., 30., 100., 300., 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6]); RHO = .0104; MAS = np.pi / 180 / 3.6e6; NST = 7.73e7; T = 5.5
@njit(cache=True, error_model="numpy")
def sig(t, S, C, fw, pE, pN, W, xe, xn, me, mn, pr, th2, o):
    """o: sn5, sn7, sn9, smallest separation (mas), largest shift (mas), acceleration and its error (mas/yr^2, size of the fitted vector)."""
    n = len(t); X = np.empty((9, n)); D = np.empty(n); sm = 1e30; big = 0.; tE_ = np.sqrt(th2)
    for i in range(n):
        x = -(xe + me * t[i] + pr * pE[i]); y = -(xn + mn * t[i] + pr * pN[i]); r2 = x * x + y * y; r = np.sqrt(r2) + 1e-9          # source minus lens
        d = th2 * r / (r2 + 2 * th2) if tE_ < 100 else .5 * (np.sqrt(r2 + 4 * th2) - r)                                             # centroid of both images, or the main image when they are resolved
        D[i] = d * (S[i] * x + C[i] * y) / r; sm = min(sm, r); big = max(big, d)
        X[0, i] = S[i]; X[1, i] = C[i]; X[2, i] = fw[i]; X[3, i] = t[i] * S[i]; X[4, i] = t[i] * C[i]; X[5, i] = t[i] ** 2 * S[i]; X[6, i] = t[i] ** 2 * C[i]; X[7, i] = t[i] ** 3 * S[i]; X[8, i] = t[i] ** 3 * C[i]
    Q = qr(X, W, np.ones(n, np.bool_), n, 9)
    for i in range(n): D[i] *= W[i]
    for a in range(9):
        if a == 5: o[0] = np.sqrt((D * D).sum())
        if a == 7: o[1] = np.sqrt((D * D).sum())
        c = 0.
        for i in range(n): c += Q[a, i] * D[i]
        for i in range(n): D[i] -= c * Q[a, i]
    o[2] = np.sqrt((D * D).sum()); o[3] = sm; o[4] = big
def main(nf, ns, seed, nd=4):
    g = np.random.default_rng(seed); names = store.names(); rows = []; j = 0; o = np.zeros(6)
    for nm in g.choice(names, nf, replace=False):
        d, s = store.load(nm); st = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet"); c = SkyCoord(s.ra0.values, s.dec0.values, unit="deg").galactic
        for i in g.choice(len(s), min(max(1, int(round(ns * len(s) / 6200))), len(s)), replace=False):
            j += 1
            if st.nt[i] < 15 or not np.isfinite(st.plx[i] + st.eplx[i] + st.pmra[i] + st.pmdec[i]): continue
            v, bad = chan_a.star(d, i); red = max(1., st.c5[i] / st.nt[i]); red = red if red < 4 else 1.; W = 1 / np.sqrt((v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2) * red); S, C = np.sin(v[1]), np.cos(v[1])
            l, b = c.l.rad[i], c.b.rad[i]; DS = min(1000 / max(st.plx[i], 2 * st.eplx[i], .1), 10000.); r_ = np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]); p2 = SkyCoord(s.ra0[i], s.dec0[i] + 1e-5, unit="deg").galactic.cartesian.xyz.value; north = (p2 - r_) / np.linalg.norm(p2 - r_); east = np.cross(north, r_)
            for k in range(len(MS)):
                for _ in range(nd):
                    DL = DS * g.uniform() ** .6; wD = .6 * DS * (DL / DS) ** (1 - 1 / .6)       # p(DL) = (1/.6) (DL/DS)^(1/.6-1) / DS
                    P = DL * r_; Rg2 = ((P[0] - 8200.) ** 2 + P[1] ** 2 + (P[2] + 20.) ** 2) / 1e6; rho = RHO * (8.2 ** 2 + 25.) / (Rg2 + 25.); V = g.normal(size=3) * 155. - np.array([12.9, 245.6, 7.8]); me, mn = np.array([V @ east, V @ north]) / 4.74 / DL * 1000 - np.array([st.pmra[i], st.pmdec[i]]); pr = 1000 / DL - 1000 / DS; th2 = 8.144 * MS[k] * pr; mu = np.hypot(me, mn)
                    Rm = max(3 * mu * T, 6 * np.sqrt(th2), (2 * th2 * mu ** 2 * T ** 2 / .05) ** (1 / 3)); r0 = .03 * min(np.sqrt(th2), mu * T); lg = np.log(Rm / r0); r = r0 * np.exp(lg * g.uniform()); f = g.uniform(0, 2 * np.pi); w = rho / MS[k] * DL ** 2 * wD * 2 * np.pi * r * r * lg * MAS ** 2 / nd
                    sig(v[0], S, C, v[5], v[6], v[7], W, r * np.sin(f), r * np.cos(f), me, mn, pr, th2, o); rows.append((k, s.g[i], DS, DL, np.sqrt(th2), mu, w, o[0], o[1], o[2], o[3], o[4], r, l, b))
    f = pd.DataFrame(rows, columns="k g DS DL thE mu w sn5 sn7 sn9 sep big r l b".split()); f["w"] *= NST / j; f["M"] = MS[f.k]; u = f.sep / f.thE; f["dm"] = 2.5 * np.log10((u * u + 2) / (u * np.sqrt(u * u + 4))); f.to_parquet(f"{R}/data/lensing/dm_fc_{seed}.parquet"); return f, j
def table(f):
    R_ = []
    for M, x in f.groupby("M"):
        a = lambda c: x.w[c].sum(); e = lambda c: np.sqrt((x.w[c] ** 2).sum()); d9 = x.sn9 > 8; z = x[d9]; md = lambda y: np.nan if not len(z) else y.values[np.argsort(y.values)][np.searchsorted(np.cumsum(z.w.values[np.argsort(y.values)]), .5 * z.w.sum())]
        R_.append(dict(M=M, sn5=a(x.sn5 > 8), sn7=a(x.sn7 > 8), sn9=a(d9), e9=e(d9), n9=d9.sum(), only_acc=a((x.sn5 > 8) & (x.sn7 < 5)), dark=a(d9 & (x.dm < .01)), u5=a(d9 & (x.sep < 5 * x.thE)), DL=md(z.DL), thE=md(z.thE), sep=md(z.sep), u=md(z.sep / z.thE), big=md(z.big), mu=md(z.mu)))
    print(pd.DataFrame(R_).round(2).to_string(index=False))
if __name__ == "__main__":
    T0 = time.time(); f, n = main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])); print(n, "stars", f"{time.time()-T0:.0f} s"); pd.set_option("display.width", 220); table(f)
