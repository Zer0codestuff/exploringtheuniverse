"""Goal F: is a short orbit really a wide, slowly moving pair of two partly resolved images? For every accepted pair: chi2 of the orbit against chi2 of two images at a fixed, linearly moving separation (5 more parameters than one star), the error of e (profile), and the best other period.
dwdstat.py data tag... | inj n (static pairs of 12 to 100 AU added to stars without orbit: how many pass the rule, with which P and e)"""
import os, sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dwdfit as F, dwdr2 as R; from dwdfc import sma; from gdr4 import fit; from scipy.optimize import least_squares, minimize_scalar; O = F.O
def data(i): b = F.epo(i); return b.t.values, b.th.values, b.w.values, b.s.values, np.ascontiguousarray(fit.design(b, 1), float)
def lin(X, y, W): p = np.linalg.lstsq(X * W[:, None], y * W, rcond=None)[0]; return p, ((y - X @ p) * W)
def static(t, s, c, w, sg, X):
    """two images, separation (dx, dy) + (vx, vy) t in mas, light ratio l"""
    W = 1 / np.hypot(sg, .03); st = []
    al = lambda q: s * (q[0] + q[2] * t) + c * (q[1] + q[3] * t)
    def f(q): y = w - F.cen(np.where(np.abs(al(q)) < 1e-6, 1e-6, al(q)), 10**(-.4 * q[4])); return np.r_[lin(X, y, W)[1], .05 * q[2:4]]
    for rho in (25, 50, 80, 120, 170, 240):
        for pa in np.arange(12) / 12 * 2 * np.pi:
            for dm in (.1, .8, 2.): q = np.array([rho * np.sin(pa), rho * np.cos(pa), 0, 0, dm]); r = f(q); st.append((np.minimum(r**2, 100).sum(), q))
    st = sorted(st, key=lambda x: x[0])[:6]; best = None
    for _, q in st:
        z = least_squares(f, q, bounds=([-500, -500, -60, -60, 0], [500, 500, 60, 60, 5]), x_scale=[5, 5, 2, 2, .2], loss="soft_l1", f_scale=4, max_nfev=60); r = f(z.x)[:-2]
        x2 = np.sort(r**2)[:int(.97 * len(r))].sum()
        if best is None or x2 < best[0]: best = (x2, z.x)
    return best
def orb(t, s, c, w, sg, X, P, e=None, trim=.97):
    """best orbit near period P; e fixed if given; returns trimmed chi2"""
    W = 1 / np.hypot(sg, .03)
    def f(q, ee):
        E = np.array([O.ecc_anom(2 * np.pi * x / np.exp(q[0]) + q[1], ee) for x in t]); u, v = np.cos(E) - ee, np.sqrt(1 - ee * ee) * np.sin(E); return lin(np.c_[X, c * u, s * u, c * v, s * v], w, W)[1]
    b = None
    for ph in np.arange(8) / 8 * 2 * np.pi:
        for e0 in ((.05, .4, .7) if e is None else (e,)):
            if e is None: r0 = f([np.log(P), ph], e0); st = [np.log(P), ph, e0]; g = lambda q: f(q[:2], np.clip(q[2], 0, .95))
            else: r0 = f([np.log(P), ph], e); st = [np.log(P), ph]; g = lambda q: f(q, e)
            v = np.minimum(r0**2, 100).sum()
            if b is None or v < b[0]: b = (v, st, g)
    z = least_squares(b[2], b[1], x_scale=[max(.002, .05 * P), .1, .05][:len(b[1])], loss="soft_l1", f_scale=4, max_nfev=60); r = b[2](z.x); return np.sort(r**2)[:int(trim * len(r))].sum(), z.x
def star(a):
    i, P, e = a
    try:
        t, th, w, sg, X = data(i); s, c = np.sin(th), np.cos(th); n = len(t); W = 1 / np.hypot(sg, .03); r5 = lin(X, w, W)[1]; x5 = np.sort(r5**2)[:int(.97 * n)].sum(); xo, qo = orb(t, s, c, w, sg, X, P); xs, qs = static(t, s, c, w, sg, X); sc = max(xo / (n - 12), .2); pe = []
        for ee in np.r_[0, np.arange(.05, .95, .05)]: pe.append((ee, (orb(t, s, c, w, sg, X, np.exp(qo[0]), ee)[0] - xo) / sc))
        pe = np.array(pe); ok = pe[pe[:, 1] < pe[:, 1].min() + 4, 0]
        return dict(source_id=i, n=n, x5=x5 / n, xo=xo / n, xs=xs / n, Po=np.exp(qo[0]), eo=float(np.clip(qo[2], 0, .95)), e_lo=ok.min(), e_hi=ok.max(), dc0=pe[0, 1] - pe[:, 1].min(), rho=np.hypot(*qs[:2]), v=np.hypot(*qs[2:4]), dm=qs[4])
    except Exception as x: return dict(source_id=i, err=repr(x)[:90])
def inj(a):
    i, k = a; g = np.random.default_rng(k)
    try:
        t, th, w, sg, X = data(i); s, c = np.sin(th), np.cos(th); px = lin(X, w, 1 / np.hypot(sg, .03))[0][2]; a_ = np.exp(g.uniform(np.log(12), np.log(100))); l = 10**(-.4 * abs(g.normal(0, 1.5))); M = 1.24; v = 2 * np.pi * np.sqrt(M / a_) * px * g.uniform(.3, 1.1); u = g.normal(size=3); u /= np.linalg.norm(u); z = g.normal(size=3); z -= z @ u * u; z /= np.linalg.norm(z); d = a_ * px * u; al = s * (d[0] + v * z[0] * t) + c * (d[1] + v * z[1] * t); two = (np.abs(al) > 140) & (l > .1); f = .5; K = ~two
        if K.sum() < 18: return dict(source_id=i, ai=a_, l=l, z=np.nan)
        y = w - f * (s * v * z[0] * t + c * v * z[1] * t) + F.cen(np.where(np.abs(al) < 1e-6, 1e-6, al), l); r = F.search(t[K], s[K], c[K], y[K], sg[K], X[K]); return r | dict(source_id=i, ai=a_, l=l, rho=np.hypot(d[0], d[1]), g=15.)
    except Exception as x: return dict(source_id=i, err=repr(x)[:90])
if __name__ == "__main__":
    from multiprocessing import Pool
    with Pool(int(os.environ.get("N", 2))) as p:
        if sys.argv[1] == "data":
            o = pd.concat([R.stars(t) for t in sys.argv[2:]]); o = o[o.acc & ~o.red & o.a.between(.1, 7.1)]; r = pd.DataFrame(p.map(star, list(zip(o.source_id, o.P, o.e)), chunksize=1)).merge(o[["source_id", "g", "a", "e", "A", "z"]], on="source_id"); r.to_parquet(F.D + "stat_" + "_".join(sys.argv[2:]) + ".parquet"); print(r.sort_values("a").round(3).to_string(index=False))
        else:
            q = pd.concat([pd.read_parquet(F.D + f"SEALED_data_{t}.parquet") for t in ("0_16", "16_17")]); q = q[q.z < 14].sample(int(sys.argv[2]), random_state=5); r = pd.DataFrame(p.map(inj, [(i, n) for n, i in enumerate(q.source_id)], chunksize=4)); r.to_parquet(F.D + "stat_inj.parquet"); k = r[r.z.notna()].copy(); k["ok"] = R.accept(k); k["am"] = sma(k.P); print(len(r), len(k), k.ok.sum()); b = pd.cut(r.ai, [12, 20, 35, 60, 100]); w = k[k.ok]; print(b.value_counts(sort=False).to_dict()); print(w[["ai", "rho", "l", "am", "e", "z", "x2"]].sort_values("am").round(3).to_string(index=False))
