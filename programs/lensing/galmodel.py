"""Forecast written before the second pass is read: lensing events among the 77.3 million scanned stars, by lens type and Einstein radius, from a standard Galaxy.
Sources: random real stars of the store with their own distance (1/parallax, at most 10 kpc), measured proper motion, visit times, scan angles and errors. Lenses: local number densities per pc^3 (table DENS), exponential disc (length 2.6 kpc), flat rotation 236 km/s,
solar motion (12.9, 245.6, 7.8) km/s, isotropic dispersion per axis. No bulge or halo lenses, no lens light.
Detectable = theta_E S/N > SN from the real visits (errors scaled to the star's own straight-line fit), light-curve gain > 50 and scatter ratio > 2 at 3 mmag noise, 3 or more epochs in the event. The completeness of the real search multiplies these numbers afterwards."""
import os, sys, time, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, scan, chan_a, refine; from scan import qr; from numba import njit
from astropy.coordinates import SkyCoord
DENS = dict(MS=.081, BD=.02, WD=4.7e-3, NS=1.0e-3, BH=1.7e-4); SIG = dict(MS=33., BD=33., WD=38., NS=200., BH=60.); H = dict(MS=300., BD=300., WD=300., NS=500., BH=300.); U = 5.; T = 10.1; MAS = np.pi / 180 / 3.6e6; NST = 7.73e7
def mass(k, n, g):
    if k == "MS": M = np.geomspace(.08, 1.1, 400); p = np.where(M < .5, M ** -1.3, .5 ** 1. * M ** -2.3) * M; return g.choice(M, n, p=p / p.sum())
    if k == "BD": return g.uniform(.03, .08, n)
    if k == "WD": return np.clip(g.normal(.62, .12, n), .4, 1.3)
    if k == "NS": return np.clip(g.normal(1.35, .12, n), 1.1, 2.1)
    M = np.geomspace(5, 40, 400); p = M ** -2.3 * M; return g.choice(M, n, p=p / p.sum())
@njit(cache=True, error_model="numpy")
def sens(t, th, W, fw, pE, pN, q, noise):
    """theta_E error, light-curve gain, scatter ratio."""
    n = len(t); S = np.sin(th); C = np.cos(th); X = np.empty((6, n)); X[0] = S; X[1] = C; X[2] = fw; X[3] = t * S; X[4] = t * C; k = np.ones(n, np.bool_); Q = qr(X, W, k, n, 5); D = np.empty(n); dm = np.empty(n)
    refine.lens_vec(q, t, S, C, pE, pN, n, D, dm); D = D * W
    for a in range(5): D -= (Q[a] * D).sum() * Q[a]
    v = ((dm - dm.mean()) ** 2).sum() / noise ** 2; return 1 / np.sqrt((D * D).sum() + 1e-12), v, 1 + v / n
def main(nf, ns, seed=1):
    g = np.random.default_rng(seed); names = store.names(); rows = []; j_ = 0
    for nm in g.choice(names, nf, replace=False):
        d, s = store.load(nm); st = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet"); ns_ = max(1, int(round(ns * len(s) / 6200))); c = SkyCoord(s.ra0.values, s.dec0.values, unit="deg").galactic
        for i in g.choice(len(s), min(ns_, len(s)), replace=False):
            j_ += 1
            if st.nt[i] < 15 or not np.isfinite(st.plx[i] + st.eplx[i] + st.pmra[i] + st.pmdec[i]): continue
            v, bad = chan_a.star(d, i); red = max(1., st.c5[i] / st.nt[i]); red = red if red < 4 else 1.; W = 1 / np.sqrt((v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2) * red)
            l, b = c.l.rad[i], c.b.rad[i]; DS = min(1000 / max(st.plx[i], 2 * st.eplx[i], .1), 10000.); r_ = np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
            e = 1e-5; p2 = SkyCoord(s.ra0[i], s.dec0[i] + e, unit="deg").galactic.cartesian.xyz.value; north = (p2 - r_) / np.linalg.norm(p2 - r_); east = np.cross(north, r_)
            for k in DENS:
                M = mass(k, 1, g)[0]; DL = g.uniform(0, DS); P = DL * r_; X, Y = P[0] - 8200., P[1]; Rg = np.hypot(X, Y); zz = abs(P[2] + 20.); rho = DENS[k] * np.exp(-(Rg - 8200) / 2600) * (.9 * np.exp(-zz / H[k]) + .1 * np.exp(-zz / 900.))
                V = 236. * np.array([Y / Rg, -X / Rg, 0]) * (1. if k != "NS" else .7) + g.normal(size=3) * SIG[k] - np.array([12.9, 245.6, 7.8]); ml = np.array([V @ east, V @ north]) / 4.74 / DL * 1000 - np.array([st.pmra[i], st.pmdec[i]]); mu = np.hypot(*ml); pr = 1000 / DL - 1000 / DS; thE = np.sqrt(8.144 * M * pr)
                u0 = g.uniform(-U, U); t0 = g.uniform(-5.24, 4.86); w = rho * DL ** 2 * DS * 2 * U * thE * mu * T * MAS ** 2
                if thE < .2: continue
                q = np.array([t0, np.log(thE / mu), u0, np.arctan2(-ml[0], -ml[1]), np.log(pr / thE)]); er, gain, ratio = sens(v[0], v[1], W, v[5], v[6], v[7], q, .003); rows.append((k, M, DS, DL, thE, thE / mu, mu, pr / thE, u0, t0, w, thE / er, gain, ratio, chan_a.nev(v[0], t0, thE / mu, u0), s.g[i], l, b))
    f = pd.DataFrame(rows, columns="k M DS DL thE tE mu piE u0 t0 w sn gain ratio nev g l b".split()); f["w"] *= NST / j_; f.to_parquet(f"{R}/data/lensing/galmodel_{seed}.parquet"); return f, j_
def table(f, SN=5):
    f["det"] = (f.sn > SN) & (f.gain > 50) & (f.ratio > 2) & (f.nev >= 3) & (f.thE < 60); B = [.2, .5, 1, 1.5, 2, 3, 5, 60]; x = f[f.det]; t = x.pivot_table(index=pd.cut(x.thE, B), columns="k", values="w", aggfunc="sum", observed=False).fillna(0)[list(DENS)]; t["all"] = t.sum(axis=1); e = x.groupby("k").w.agg(lambda z: np.sqrt((z ** 2).sum()))
    print(t.round(3).to_string()); print("sum  ", t.sum().round(2).to_dict()); print("Monte Carlo error", e.round(3).to_dict()); print("inside the data (2014.6 to 2020.0):", x[x.t0.between(-2.95, 2.55)].groupby("k").w.sum().round(2).to_dict()); print("median tE d, thE by type:", {k: (round(z.tE.median() * 365), round(z.thE.median(), 2)) for k, z in x.groupby("k")}); return t
if __name__ == "__main__":
    T0 = time.time(); f, n = main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1); print(n, "stars", f"{time.time()-T0:.0f} s"); pd.set_option("display.width", 200); table(f); table(f, 8)
