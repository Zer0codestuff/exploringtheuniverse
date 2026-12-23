"""theta_E expected for every published long event from a standard Galaxy WITH bulge lenses and sources, given its direction, tE, parallax of the source and published piE; then one factor s = real theta_E / model and a share f0 of events without any shift.
Lenses and sources: thin disc (local stars 0.081, brown dwarfs 0.02, white dwarfs 0.0047, neutron stars 0.001, black holes 0.00017 per pc^3; scale length 2.6 kpc, heights as galmodel.py), bar (Dwek G2: 1.58, 0.62, 0.43 kpc, 30 degrees, 9.9 stars per pc^3 in the centre as Zhu et al. 2017 scaled to the local 0.101, dispersion 120 km/s per axis; old mixture). Sources: density x DS^(2 - 2 beta), beta = 1.
bulgemodel.py [variant ...]   variants: std nobulge norem rem2 beta0 plxoff"""
import os, sys, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; D = "data/lensing/long/pub"
KT = ("MS", "BD", "WD", "NS", "BH"); LOC = np.array([.081, .02, .0047, .001, .00017]); BUL = np.array([.081, .02, .0125, .001, .0003]); HZ = np.array([300., 300., 300., 500., 300.]); SG = np.array([33., 33., 38., 200., 60.]); K = 8.144
def mass(k, g):
    n = len(k); m = np.empty(n); x = np.geomspace(.08, 1.1, 400); p = np.where(x < .5, x ** -1.3, .5 * x ** -2.3) * x; b = np.geomspace(5, 40, 400); q = b ** -1.3
    return np.select([k == 0, k == 1, k == 2, k == 3], [g.choice(x, n, p=p / p.sum()), g.uniform(.03, .08, n), np.clip(g.normal(.62, .12, n), .4, 1.3), np.clip(g.normal(1.35, .12, n), 1.1, 2.1)], g.choice(b, n, p=q / q.sum()))
def disc(P, h): Rg = np.hypot(P[0] - 8200, P[1]); z = np.abs(P[2] + 20.); return np.exp(-(Rg - 8200) / 2600) * (.9 * np.exp(-z / h) + .1 * np.exp(-z / 900.))
def bar(P):
    x, y = (P[0] - 8200) / 1e3, P[1] / 1e3; a = np.radians(30.); X, Y, Z = x * np.cos(a) - y * np.sin(a), x * np.sin(a) + y * np.cos(a), (P[2] + 20) / 1e3; r = (((X / 1.58) ** 2 + (Y / .62) ** 2) ** 2 + (Z / .43) ** 4) ** .25; return np.exp(-.5 * r * r) * (np.hypot(x, y) < 2.4 + 1.) / .101 * 9.9    # near end at positive l
def velo(P, isb, sg, g, slow):
    X, Y = P[0] - 8200., P[1]; Rg = np.hypot(X, Y) + 1.; n = len(X); V = g.normal(size=(3, n)) * np.where(isb, 120., sg); c = np.where(isb, 0., 236. * slow); V[0] += c * Y / Rg; V[1] += -c * X / Rg; return V - np.array([12.9, 245.6, 7.8])[:, None]
def model(e, pi, wp, var="std", n=400000, seed=1):
    g = np.random.default_rng(seed); l, b = np.radians(e.l), np.radians(e.b); r = np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]); E = np.array([-np.sin(l), np.cos(l), 0.]); N = np.cross(r, E); d = np.linspace(100, 13000, 400); P = r[:, None] * d; ds, bs = disc(P, 300.), bar(P) * (var != "nobulge"); beta = 0. if var == "beta0" else 1.; f = (ds + bs) * d ** (2 - 2 * beta)
    if var != "plxoff" and np.isfinite(e.plx) and e.eplx > 0: f = f * np.exp(-.5 * ((1000 / d - e.plx) / np.hypot(1.2 * e.eplx, .03)) ** 2) + 1e-30
    f = np.maximum(f, 0); i = g.choice(len(d), n, p=f / f.sum()); DS = d[i] + g.uniform(-16, 16, n); sb = g.uniform(size=n) < bs[i] / (ds[i] + bs[i]); u = g.uniform(size=n); DL = DS * u; PL = r[:, None] * DL; k = g.integers(0, 5, n); L_ = LOC.copy(); B_ = BUL.copy()
    if var == "norem": L_[2:] = B_[2:] = 0
    if var == "rem2": L_[2:] *= 2; B_[2:] *= 2
    a, c = L_[k] * disc(PL, HZ[k]), B_[k] * bar(PL) * (var != "nobulge"); lb = g.uniform(size=n) < c / (a + c + 1e-30); M = mass(k, g); pr = 1000 / DL - 1000 / DS; th = np.sqrt(K * M * pr); vL = velo(PL, lb, SG[k], g, np.where(k == 3, .7, 1.)); vS = velo(r[:, None] * DS, sb, 33., g, 1.); m = [(vL.T @ q) / DL / 4.74e-3 - (vS.T @ q) / DS / 4.74e-3 for q in (E, N)]; mu = np.hypot(*m); tE = th / mu * 365.25
    w = (a + c) * DL ** 2 * DS * th * mu * np.exp(-.5 * (np.log(tE / e.tE) / .1) ** 2)
    if pi is not None: w = w * np.interp(np.log(pr / th), LP, kde(pi, wp))
    return th, w, M, lb
LP = np.linspace(np.log(1e-3), np.log(10), 200)
def kde(s, ws): H = np.zeros(len(LP)); [np.add(H, y * np.exp(-.5 * ((LP - x) / .23) ** 2), out=H) for x, y in zip(np.log(np.maximum(s, 1e-3)), ws / ws.sum())]; return H
def scale(th, e, m, w):
    z = np.random.default_rng(3).normal(size=400); S, F = np.geomspace(.3, 2, 90), np.linspace(0, .5, 26); L0 = np.exp(-.5 * (th / e) ** 2) / e; A = np.array([np.mean(np.exp(-.5 * ((th[:, None] - s * m[:, None] * np.exp(w[:, None] * z)) / e[:, None]) ** 2), axis=1) / e for s in S]); L = np.array([[np.log(.97 * ((1 - f) * a + f * L0) + .03 / 5).sum() for f in F] for a in A]); p = np.exp(L - L.max()); q = lambda c, x: "%.2f (%.2f to %.2f)" % tuple(np.interp([.5, .16, .84], np.cumsum(c) / c.sum(), x)); return q(p.sum(1), S), q(p.sum(0), F)
if __name__ == "__main__":
    from astropy.coordinates import SkyCoord; g = np.random.default_rng(8); d = pd.read_parquet(D + "/why.parquet"); L = pd.read_parquet(D + "/list.parquet").set_index("source_id"); Q = pd.read_csv(D + "/published_piE.csv"); C = pd.read_parquet(D + "/chains.parquet"); d = d[(d.gm < 18) & (d.e_n > 0) & (d.e_n < .6) & (d.fs > .95)].reset_index(drop=True); c = SkyCoord(d.ra.values, d.dec.values, unit="deg").galactic; d["l"], d["b"] = c.l.wrap_at("180d").deg, c.b.deg; d["plx"] = L.paczynski3_varpi_source.reindex(d.source_id).values; d["eplx"] = L.paczynski3_varpi_source_error.reindex(d.source_id).values; print(len(d), "unblended events;", (d.l.abs() < 10).sum(), "towards the bulge")
    for var in sys.argv[1:] or ["std"]:
        O = []
        for e in d.itertuples():
            q = Q[(Q.source_id == e.source_id) & (Q.ref == e.ref)]; pi = wp = None
            if e.ref == "Golovich 2022": pi = g.choice(C[C.name.isin(q.name)].piE.values, 150); wp = np.maximum(pi, .005) ** -2.
            else:
                q = q[(q.pN_e > 0) & (q.pE_e > 0) & np.isfinite(q.pN_e + q.pE_e)]; q = q[q.chi2.isna() | (q.chi2 < q.chi2.min() + 50)]
                if len(q): pi = np.concatenate([np.hypot(g.normal(a, b, 100), g.normal(x, y, 100)) for a, b, x, y in zip(q.pN, q.pN_e, q.pE, q.pE_e)]); wp = np.maximum(pi, .005) ** -2.                # samples flat in the piE plane; per ln piE and averaged over the direction: divide by piE^2
            th, w, M, lb = model(e, pi, wp, var); j = np.argsort(th); cw = np.cumsum(w[j]) / w.sum(); a = np.interp([.16, .5, .84], cw, th[j]); O.append((*a, (w * lb).sum() / w.sum(), (w * (M > 1.1)).sum() / w.sum(), (w * M).sum() / w.sum(), w.sum() ** 2 / (w * w).sum()))
        o = pd.DataFrame(O, columns="b16 b50 b84 fbar fdark meanM nef".split()); x = pd.concat([d.reset_index(drop=True), o], axis=1); x.to_parquet(D + f"/bm_{var}.parquet"); W = .5 * np.log(x.b84 / x.b16).values; ok = x.nef > 30
        for lab, k in (("all", ok), ("bulge |l|<10", ok & (x.l.abs() < 10)), ("elsewhere", ok & (x.l.abs() > 10)), ("piE known", ok & (x.piE_use != "none")), ("G<17", ok & (x.gm < 17))): s, f0 = scale(x.th_n[k].values, 1.3 * x.e_n[k].values, x.b50[k].values, W[k]); print(f"{var:8s} {lab:13s} n {k.sum():3d}  model median {x.b50[k].median():.2f} (disc-only {x.th50[k].median():.2f})  bar lenses {x.fbar[k].mean():.2f}  s {s}  share without shift {f0}", flush=True)
