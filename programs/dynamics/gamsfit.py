"""Own fits of the raw epochs of the GAMS companions that are dark in both light tests (0.8 to 2.5 Msun) and of as many ordinary ones: does the orbit (A, e) hold, and can an ordinary white dwarf (0.62 Msun) on the same scans come out heavy and eccentric? get | fit"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import cdnraw, gdr4.epochs as ep, lightecc as L; from gdr4 import fit; from scipy.optimize import minimize; from numba import njit
from importlib.machinery import SourceFileLoader; O = SourceFileLoader("orbfit", "nodes/dark-companions-100pc/lib/orbfit.py").load_module(); D = "data/dynamics/light/"
EGF = np.array([0, .2, .4, .55, .68, .78, .86, .92]); FGF = np.arange(48) / 48 * 2 * np.pi
def epo(i):
    """raw golden epochs from the bulk store (G < 16), else DataLink"""
    return cdnraw.load(i) if os.path.exists(f"data/dynamics/raw/{i}.parquet") else ep.load(i)
def sample():
    d = L.load("gams").merge(pd.read_parquet(D + "gams_q.parquet"), on="source_id"); d = d[(d.qA > .8) & (d.qB > .8)]; h = d[d.m2.between(.8, 2.5)]; o = d[d.m2.between(.55, .75)]
    i = [((np.log(o.P) - np.log(x.P)).abs() / .1 + (o.phot_g_mean_mag - x.phot_g_mean_mag).abs() / .5 + (o.M1 - x.M1).abs() / .1).idxmin() for x in h[h.m2 < 1.2].itertuples()]; return pd.concat([h.assign(group="heavy"), o.loc[sorted(set(i))].assign(group="ordinary")])
def orb(t, s, c, w, sg, X, G, P0):
    """orb1 with outlying transits (6 robust sigma) removed, at most 10%"""
    k = np.ones(len(t), bool)
    for it in range(4):
        r = orb1(t[k], s[k], c[k], w[k], sg[k], X[k], G, P0); f = model(t, s, c, X, r); z = (w - f) / np.hypot(sg, .02); m = np.median(z[k]); q = 1.4826 * np.median(np.abs(z[k] - m)); k2 = np.abs(z - m) < 6 * max(q, 1)
        if (k2 == k).all() or k2.mean() < .9: break
        k = k2
    return r | dict(cut=int((~k).sum()))
def model(t, s, c, X, r):
    k = np.sqrt(1 - r["e"]**2); E = np.array([O.ecc_anom(2 * np.pi * x / r["P"] + r["ph"], r["e"]) for x in t]); u, v = np.cos(E) - r["e"], k * np.sin(E); p = r["TI"]; return X @ r["q"] + c * (p[0] * u + p[2] * v) + s * (p[1] * u + p[3] * v)
def orb1(t, s, c, w, sg, X, G, P0):
    """best orbit near the period P0 (15%), free eccentricity; errors scaled by a noise floor so that chi2 = 1"""
    j = G
    for it in range(4):
        W = 1 / np.hypot(sg, j); Q, _ = np.linalg.qr(X * W[:, None]); r = w * W; r = r - Q @ (Q.T @ r); PG = P0 * (1 + min(.1, .12 * P0) * np.linspace(-1, 1, 17)) if it == 0 else np.array([b[0]]); 
        if it == 0: o, _ = O.grid(PG, EGF, FGF, t, s, c, W, Q, r); m = o.min(0); st = [(e, f) for e in range(len(EGF)) for f in [int(np.argmin(m[e]))]]; st = sorted(st, key=lambda z: m[z])[:5]; st = [(PG[int(np.argmin(o[:, e, f]))], EGF[e], FGF[f]) for e, f in st]
        else: st = [b]
        f = lambda q: O.shape(np.exp(q[0]), min(max(q[1], 0), .95), q[2], t, s, c, W, Q, r)[0] * (1 + 10 * max(-q[1], 0) + 10 * max(q[1] - .95, 0)); z = min((minimize(f, [np.log(a), e, g], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3, maxiter=600, initial_simplex=[[np.log(a), e, g], [np.log(a) + .03, e, g], [np.log(a), min(e + .08, .93), g], [np.log(a), e, g + .15]])) for a, e, g in st), key=lambda z: z.fun); b = (np.exp(z.x[0]), float(np.clip(z.x[1], 0, .95)), z.x[2]); nu = len(t) - X.shape[1] - 7; x2 = z.fun / nu
        if abs(x2 - 1) < .05 or (x2 < 1 and j < 1e-3): break
        j = np.sqrt(max(j**2 + (x2 - 1) * np.median(np.hypot(sg, j))**2, 0))
    x, p = O.shape(*b, t, s, c, W, Q, r); y = np.empty((len(t), 4)); k = np.sqrt(1 - b[1]**2)
    for i in range(len(t)): E = O.ecc_anom(2 * np.pi * t[i] / b[0] + b[2], b[1]); u, v = np.cos(E) - b[1], k * np.sin(E); y[i] = c[i] * u, s[i] * u, c[i] * v, s[i] * v
    q = np.linalg.lstsq(X * W[:, None], (w - y @ p) * W, rcond=None)[0]; return dict(P=b[0], e=b[1], ph=b[2], TI=p, a0=O.semi(p), j=j, x2=x2, q=q, n=len(t), dl=(r @ r - x) / 2)
def one(a):
    i, P, plx, M1, m2, seed = a; g = np.random.default_rng(seed)
    try:
        b = epo(i); t, th, w, sg = b.t.values, b.th.values, b.w.values, b.s.values; s, c = np.sin(th), np.cos(th); X = fit.design(b, 1); r = orb(t, s, c, w, sg, X, .05, P); px = r["q"][2]; R = [dict(source_id=i, kind="data", P=r["P"], e=r["e"], plx=px, A=r["a0"] / px / r["P"]**(2 / 3), j=r["j"], x2=r["x2"], n=r["n"], dl=r["dl"])]; S = np.hypot(sg, r["j"])
        for k in range(6 if m2 < 1.2 else 0):
            e0 = min(abs(g.normal(.1, .09)), .5) if k < 4 else g.uniform(.3, .8); A0 = .62 / (.62 + M1)**(2 / 3); a0 = A0 * plx * P**(2 / 3); ci, om, Om = g.uniform(-1, 1), *g.uniform(0, 2 * np.pi, 2); TI = a0 * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci, np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci, -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci, -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci]); ph = g.uniform(0, 2 * np.pi); E = np.array([O.ecc_anom(2 * np.pi * x / P + ph, e0) for x in t]); u, v = np.cos(E) - e0, np.sqrt(1 - e0**2) * np.sin(E); y = c * (TI[0] * u + TI[2] * v) + s * (TI[1] * u + TI[3] * v) + X[:, 2] * plx + S * g.standard_normal(len(t)); q = orb(t, s, c, y, sg, X, .05, P); R.append(dict(source_id=i, kind="inj", e0=e0, A0=A0, P=q["P"], e=q["e"], plx=q["q"][2], A=q["a0"] / q["q"][2] / q["P"]**(2 / 3), j=q["j"], x2=q["x2"], n=q["n"], dl=q["dl"]))
        return R
    except Exception as x: return [dict(source_id=i, kind="fail", err=repr(x)[:100])]
if __name__ == "__main__":
    d = sample(); print(d.group.value_counts().to_dict(), flush=True)
    if sys.argv[1] == "get":
        ids = d.source_id.tolist(); [ep.fetch(ids[k:k + 50]) for k in range(0, len(ids), 50)]; print("done")
    else:
        from multiprocessing import Pool; d = d[[os.path.exists(f"data/dynamics/raw/{i}.parquet") or os.path.exists(f"{ep.CACHE}/EPOCH_ASTROMETRY/{i}.parquet") for i in d.source_id]]; print("with epochs", len(d)); d = d.head(int(sys.argv[2])) if len(sys.argv) > 2 else d; T = [(int(r.source_id), r.P, r.plx, r.M1, r.m2 if r.group == "heavy" else 9., k) for k, r in enumerate(d.itertuples())]
        with Pool(3) as p: R = pd.DataFrame([x for y in p.imap_unordered(one, T, chunksize=2) for x in y])
        R = R.merge(d[["source_id", "group", "m2", "M1"]], on="source_id"); R.to_parquet(D + "gamsfit.parquet"); print(R.kind.value_counts().to_dict())
