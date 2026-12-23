"""Order 1: velocities of the dark GAMS companions against the curve predicted from the astrometric orbit alone (own fits of the raw epochs, no velocity used).
v = gamma + s * v_pred(t); the sign of s is free (astrometry does not know which node approaches), its size is 1 if orbit, parallax and dark companion are right."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import gamsfit as G; from gdr4 import fit; O = G.O; D = G.D; VK = 4.740470446      # km/s per au/yr
def vz(P, e, ph, TI, plx, t):
    """velocity [km/s] of the star along the line of sight for a dark companion, up to the sign"""
    A, B, F, H = TI; u = (A * A + B * B + F * F + H * H) / 2; v = A * H - B * F; a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0))); C2 = max(a * a - A * A - B * B, 0); H2 = max(a * a - F * F - H * H, 0); C = np.sqrt(C2); Hh = np.sqrt(H2); Hh = -Hh if (A * F + B * H) > 0 else Hh      # C H = -(A F + B G)
    E = np.array([O.ecc_anom(2 * np.pi * x / P + ph, e) for x in t]); n = 2 * np.pi / P; Ed = n / (1 - e * np.cos(E)); return VK / plx * (C * -np.sin(E) * Ed + Hh * np.sqrt(1 - e * e) * np.cos(E) * Ed)
def astro(i, P, draws=60, seed=0):
    b = G.epo(i); t, th, w, sg = b.t.values, b.th.values, b.w.values, b.s.values; s, c = np.sin(th), np.cos(th); X = fit.design(b, 1); r = G.orb(t, s, c, w, sg, X, .05, P); z = np.abs(w - G.model(t, s, c, X, r)); S = np.hypot(sg, r["j"]) * np.sqrt(max(r["x2"], 1)); k = z < 6 * np.maximum(S, 1.4826 * np.median(z))
    x0 = np.r_[np.log(r["P"]), r["e"], r["ph"], r["TI"], r["q"]]; f = lambda x: G.model(t, s, c, X, dict(P=np.exp(x[0]), e=min(max(x[1], 0), .97), ph=x[2], TI=x[3:7], q=x[7:]))[k] / S[k]; h = np.r_[1e-5, 1e-4, 1e-4, np.full(9, 1e-4)]; sg_ = -1 if r["e"] > .96 else 1; J = np.stack([(f(x0 + h[m] * np.eye(12)[m]) - f(x0 - (h[m] if m != 1 or r["e"] > 1e-4 else 0) * np.eye(12)[m])) / (h[m] * (2 if m != 1 or r["e"] > 1e-4 else 1)) for m in range(12)], 1); C = np.linalg.pinv(J.T @ J); Z = np.random.default_rng(seed).multivariate_normal(x0, C, draws, check_valid="ignore"); return r, x0, Z
def slope(v, ev, p):
    """robust fit v = gamma + s p: errors times a common factor 1 to 2 plus a free share (up to 90%) of false correlation peaks, flat over 1,500 km/s; returns s, its error (likelihood curvature), ln likelihood gain over s = 0, factor, share of false peaks"""
    from scipy.optimize import minimize
    def nl(q, y=None):
        f = 1 + 1 / (1 + np.exp(-q[2])); w = .9 / (1 + np.exp(-q[3])); S2 = (ev * f)**2 + .3**2; z = v - q[0] - (q[1] if y is None else y) * p; return -np.log((1 - w) * np.exp(-.5 * z**2 / S2) / np.sqrt(2 * np.pi * S2) + w / 1500).sum() + .02 * (q[2] + 2)**2 + .02 * (q[3] + 2)**2
    h_ = np.array([np.sum(np.abs(v - x) < 25) for x in v]); m = np.median(v[np.abs(v - v[h_.argmax()]) < 25]); o = dict(xatol=1e-3, fatol=1e-4, maxiter=1500); B = min((minimize(nl, [m + d, x, -2, -1], method="Nelder-Mead", options=o) for x in (-1, -.3, .3, 1) for d in (-8, 0, 8)), key=lambda z: z.fun); x = B.x; h = .05
    pr = lambda y: min((minimize(lambda q: nl([q[0], 0, q[1], q[2]], y), [x0, x[2], x[3]], method="Nelder-Mead", options=o).fun for x0 in (x[0], m)))
    return x[1], 1 / max((pr(x[1] + h) + pr(x[1] - h) - 2 * pr(x[1])) / h**2, 1e-9)**.5, pr(0.) - B.fun, 1 + 1 / (1 + np.exp(-x[2])), .9 / (1 + np.exp(-x[3]))
SG = np.linspace(-3, 3, 61)
def profile(v, ev, p):
    """ln likelihood on a grid of s, all other parameters free"""
    from scipy.optimize import minimize
    m0 = np.median(v[np.abs(v - v[np.array([np.sum(np.abs(v - x) < 25) for x in v]).argmax()]) < 25]); o = np.empty(len(SG)); X = {}
    def nl(q, y): f = 1 + 1 / (1 + np.exp(-q[1])); w = .9 / (1 + np.exp(-q[2])); S2 = (ev * f)**2 + .3**2; z = v - q[0] - y * p; return -np.log((1 - w) * np.exp(-.5 * z**2 / S2) / np.sqrt(2 * np.pi * S2) + w / 1500).sum() + .02 * (q[1] + 2)**2 + .02 * (q[2] + 2)**2
    for k, y in enumerate(SG): o[k] = -min(minimize(nl, [m0 + d, -2, -1], args=(y,), method="Nelder-Mead", options=dict(xatol=1e-2, fatol=1e-3)).fun for d in (-8, 0, 8))
    return o
def stack(L):
    """common |s| of a group, sign free for every star"""
    n = len(SG) // 2; a = np.stack([np.logaddexp(l[n:], l[n::-1]) for l in L]).sum(0); return SG[n:], a - a[0]
def prof1(a):
    i, P, V, j = a
    try: r, x0, Z = astro(i, P, 2); t, v, e = V; return i, j, profile(v, e, vz(np.exp(x0[0]), min(max(x0[1], 0), .97), x0[2], x0[3:7], x0[9], t))
    except Exception: return None
def one(a):
    i, P, V = a
    try:
        r, x0, Z = astro(i, P); t, v, e = V; U = lambda x, tt: vz(np.exp(x[0]), min(max(x[1], 0), .97), x[2], x[3:7], x[9], tt); p = U(x0, t); s, es, dl, ff, wild = slope(v, e, p); s, p = (s, p) if s > 0 else (-s, -p); S = [abs(slope(v, e, U(z, t))[0]) for z in Z[:6]]; g = np.linspace(0, np.exp(x0[0]), 400); K = np.ptp(U(x0, g)) / 2
        return dict(source_id=i, nrv=len(t), s=s, es=es, s_lo=np.percentile(S, 16), s_hi=np.percentile(S, 84), dl=dl, f=ff, wild=wild, K=K, Kerr=np.std([np.ptp(U(z, g)) / 2 for z in Z]), Pf=r["P"], ef=r["e"], j=r["j"], cov=np.ptp(p) / 2 / K, med_e=np.median(e))
    except Exception as x: return dict(source_id=i, err=repr(x)[:80])
def rv(q):
    q = q[q.radial_velocity.notna() & (q.radial_velocity_error > 0) & (q.radial_velocity_error < 40)]; o = {}
    for i, d in q.groupby("source_id"):
        t = (d.obs_time_rv.astype(float).values + d.obs_time_bary_corr.astype(float).values / 86400e9) / 365.25 - 7.5; v, e = d.radial_velocity.astype(float).values, d.radial_velocity_error.astype(float).values; k = np.ones(len(v), bool); o[int(i)] = (t[k], v[k], e[k])
    return o
if __name__ == "__main__":
    import os; from multiprocessing import Pool; d = G.sample(); d = d[d.radial_velocity.notna()]; V = rv(pd.read_parquet(D + "gams_rv.parquet")); T = [(int(r.source_id), r.P, V[r.source_id]) for r in d.itertuples() if r.source_id in V and len(V[r.source_id][0]) >= 4 and os.path.exists(f"data/dynamics/raw/{r.source_id}.parquet")]; print("stars with at least 4 velocities and raw epochs", len(T), "of", len(V))
    with Pool(3) as p: R = pd.DataFrame(p.map(one, T, chunksize=4))
    R = R.merge(d[["source_id", "group", "m2", "M1", "e", "P", "phot_g_mean_mag", "nss_solution_type"]], on="source_id"); R.to_parquet(D + "gamsrv.parquet"); print(R.err.value_counts().head() if "err" in R else "no failures")
    R["pm"] = R.Kerr / R.K; print(R.sort_values("m2")[["source_id", "group", "m2", "e", "ef", "P", "K", "Kerr", "nrv", "med_e", "s", "es", "s_lo", "s_hi", "dl", "f", "wild", "cov", "j", "nss_solution_type"]].round(2).to_string())
