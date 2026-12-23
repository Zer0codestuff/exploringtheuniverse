"""Goal F: blind orbit search for nearby white dwarfs. For every star: single-star fit, periodogram of circular orbits (0.02 to 8 yr), eccentric refinement, outlying transits removed.
z = (n - 12) / 2 * ln(chi2 single / chi2 orbit) does not depend on the scale of the errors.   dwdfit.py data|null|inj Gmin Gmax [n per star]
data: results go to a sealed file and only counts are printed, until the rule stands in LOG.md. null: signs of whole visits flipped. inj: orbits of known size added to stars without a detection."""
import os, sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import cdnraw, gdr4.epochs as ep; from gdr4 import fit; from scipy.optimize import minimize; from importlib.machinery import SourceFileLoader
O = SourceFileLoader("orbfit", "nodes/dark-companions-100pc/lib/orbfit.py").load_module(); D = "data/dynamics/dwd/"; F = np.arange(.12, 50, .045); EG = np.array([0, .3, .55, .75, .88]); FG = np.arange(18) / 18 * 2 * np.pi; Z0 = np.zeros(1); ZT = 14.
def epo(i): return cdnraw.load(i) if os.path.exists(f"data/dynamics/raw/{i}.parquet") else ep.load(i)
def has(i): return os.path.exists(f"data/dynamics/raw/{i}.parquet") or os.path.exists(f"{ep.CACHE}/EPOCH_ASTROMETRY/{i}.parquet")
def search(t, s, c, w, sg, X):
    k = np.ones(len(t), bool); PG = 1 / F
    for it in range(3):
        T, S, C, W, Y, XX = t[k], s[k], c[k], 1 / np.hypot(sg[k], .03), w[k], X[k]; Q, _ = np.linalg.qr(XX * W[:, None]); r = Y * W; r = r - Q @ (Q.T @ r); x0 = r @ r; n = len(T)
        if it == 0:
            o = O.grid(PG, Z0, Z0, T, S, C, W, Q, r)[0][:, 0, 0]; top = []
            for i in np.argsort(o):
                if all(abs(F[i] - F[j]) > .12 for j in top): top.append(i)
                if len(top) == 8: break
            g = O.grid(PG[top], EG, FG, T, S, C, W, Q, r)[0]; st = []
            for a in range(8): e, f = np.unravel_index(np.argmin(g[a]), g[a].shape); st.append((g[a, e, f], PG[top[a]], EG[e], FG[f]))
            st = sorted(st)[:4] + [(o[top[0]], PG[top[0]], .1, 0.)]
        else: st = [(b[0], b[1], b[2], b[3])]
        fun = lambda q: O.shape(min(max(np.exp(q[0]), .015), 12), min(max(q[1], 0), .95), q[2], T, S, C, W, Q, r)[0] * (1 + 10 * max(-q[1], 0) + 10 * max(q[1] - .95, 0) + max(q[0] - np.log(12), 0) + max(np.log(.015) - q[0], 0)); R = []
        for _, P, e, f in st: h = min(.02 * P, .05) + .004 * P * P; z = minimize(fun, [np.log(P), e, f], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3, maxiter=500, initial_simplex=[[np.log(P), e, f], [np.log(P + h), e, f], [np.log(P), e + (.1 if e < .8 else -.1), f], [np.log(P), e, f + .4]])); R.append((z.fun, np.exp(z.x[0]), float(np.clip(z.x[1], 0, .95)), z.x[2]))
        b = min(R); x1, p = O.shape(b[1], b[2], b[3], T, S, C, W, Q, r); E = np.array([O.ecc_anom(2 * np.pi * x / b[1] + b[3], b[2]) for x in t]); u, v = np.cos(E) - b[2], np.sqrt(1 - b[2]**2) * np.sin(E); y = c * (p[0] * u + p[2] * v) + s * (p[1] * u + p[3] * v); q = np.linalg.lstsq(XX * W[:, None], (Y - y[k]) * W, rcond=None)[0]; d = w - y - X @ q; m = np.median(d[k]); h = max(1.4826 * np.median(np.abs(d[k] - m)), .02); k2 = np.abs(d - m) < 6 * np.hypot(h, sg)
        if (k2 == k).all() or k2.mean() < .88: break
        k = k2
    A5 = np.linalg.lstsq(XX * W[:, None], Y * W, rcond=None)[0]; return dict(z=(n - 12) / 2 * np.log(x0 / x1), P=b[1], e=b[2], a0=O.semi(p), plx=q[2], plx5=A5[2], rms5=np.sqrt(np.mean((Y - XX @ A5)**2)), rms=np.sqrt(np.mean(d[k]**2)), n=n, cut=int((~k).sum()), x2=x1 / (n - 12))
def cen(r, l, sig=48.):
    """centroid (cross-correlation with the line spread) of a pair with separation r (mas, along scan) and light ratio l, from the brighter star"""
    x = np.linspace(-.25, 1.25, 61); R_ = r[:, None]; c = x[None] * R_; f = np.exp(-c**2 / (4 * sig**2)) + l * np.exp(-(R_ - c)**2 / (4 * sig**2)); i = np.clip(f.argmax(1), 1, 59); k = np.arange(len(r)); a, b, d = f[k, i - 1], f[k, i], f[k, i + 1]; h = a - 2 * b + d; return r * (x[i] + np.where(np.abs(h) > 1e-15, .5 * (a - d) / np.where(np.abs(h) > 1e-15, h, 1), 0) * (x[1] - x[0]))
def one(a):
    i, g, mode, nk = a; rng = np.random.default_rng(i % 2**32 + dict(data=0, null=1, inj=2, inj2=3)[mode])
    try:
        b = epo(i)
        if b is None or len(b) < 18: return [dict(source_id=i, g=g, err=f"n {0 if b is None else len(b)}")]
        t, th, w, sg = b.t.values, b.th.values, b.w.values, b.s.values; s, c = np.sin(th), np.cos(th); X = fit.design(b, 1); X = np.ascontiguousarray(X, float); vis = np.cumsum(np.r_[0, np.diff(t) > 2 / 365.25]); nv = vis[-1] + 1; out = []
        if mode == "data": return [search(t, s, c, w, sg, X) | dict(source_id=i, g=g, nv=nv)]
        W = 1 / np.hypot(sg, .03); q = np.linalg.lstsq(X * W[:, None], w * W, rcond=None)[0]; r = w - X @ q; px = q[2]
        for k in range(nk):
            y = X @ q + r * rng.choice([-1., 1.], nv)[vis]; x = {}
            if mode == "inj":
                y = w.copy(); a_ = np.exp(rng.uniform(np.log(.05), np.log(10))); M = np.clip(rng.normal(.62, .12, 2), .2, 1.2).sum(); P = np.sqrt(a_**3 / M); dq = rng.uniform(0, .6); e = rng.uniform(0, .9); a0 = a_ * dq * px; ci, om, Om, ph = rng.uniform(-1, 1), *rng.uniform(0, 2 * np.pi, 3); TI = a0 * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci, np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci, -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci, -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci])
                E = np.array([O.ecc_anom(2 * np.pi * v / P + ph, e) for v in t]); u, v = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); y = y + c * (TI[0] * u + TI[2] * v) + s * (TI[1] * u + TI[3] * v); x = dict(ai=a_, Mi=M, Pi=P, dq=dq, ei=e, a0i=a0, plxi=px)
            if mode == "inj2":
                a_ = np.exp(rng.uniform(np.log(.05), np.log(16))); m1, m2 = np.clip(rng.normal(.62, .12, 2), .2, 1.2); l = 10**(-.4 * abs(rng.normal(0, 1.5))); P = np.sqrt(a_**3 / (m1 + m2)); e = rng.uniform(0, .9) if rng.random() < .5 else rng.uniform(0, .3); ci, om, Om, ph = rng.uniform(-1, 1), *rng.uniform(0, 2 * np.pi, 3); rr = a_ * px; TI = rr * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci, np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci, -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci, -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci])
                E = np.array([O.ecc_anom(2 * np.pi * v / P + ph, e) for v in t]); u, v = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); al = c * (TI[0] * u + TI[2] * v) + s * (TI[1] * u + TI[3] * v); y = w - al * m2 / (m1 + m2) + cen(al, l); two = (np.abs(al) > 140) & (l > .1); x = dict(ai=a_, Mi=m1 + m2, Pi=P, dq=abs(m2 / (m1 + m2) - l / (1 + l)), l=l, ei=e, plxi=px, lost=two.mean())
                if (~two).sum() < 18: out.append(dict(z=np.nan, source_id=i, g=g) | x); continue
                K = ~two; out.append(search(t[K], s[K], c[K], y[K], sg[K], X[K]) | x | dict(source_id=i, g=g, nv=nv)); continue
            out.append(search(t, s, c, y, sg, X) | x | dict(source_id=i, g=g, nv=nv))
        return out
    except Exception as x: return [dict(source_id=i, g=g, err=repr(x)[:90])]
if __name__ == "__main__":
    from multiprocessing import Pool; mode, lo, hi = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); nk = int(sys.argv[4]) if len(sys.argv) > 4 else 1; S = os.environ.get("SET", "near"); d = pd.read_parquet(D + dict(near="sample", far="sample2", mid="sample3")[S] + ".parquet"); d = d[(d.parallax > (5 if S != "near" else 10)) & (d.g > lo) & (d.g <= hi)]; d = d[d.source_id.map(has)]; tag = f"{lo:g}_{hi:g}" + ("" if S == "near" else "_" + S)
    if mode != "data": q = pd.read_parquet(D + f"SEALED_data_{tag}.parquet"); d = d[d.source_id.isin(q.source_id[q.z < ZT])]
    if len(sys.argv) > 5: d = d.sample(int(sys.argv[5]), random_state=1); tag += "_t"
    T = [(int(i), g, mode, nk) for i, g in zip(d.source_id, d.g)]; R = []
    with Pool(int(os.environ.get("NP", 3))) as p:
        for r in p.imap_unordered(one, T, chunksize=8): R += r
    r = pd.DataFrame(R); r.to_parquet(D + (f"SEALED_data_{tag}.parquet" if mode == "data" else f"{mode}_{tag}.parquet")); ok = r[r.z.notna()]; print(mode, tag, len(T), "stars,", len(ok), "fits;", (r.err.str[:30].value_counts().head(4).to_dict() if "err" in r else "no errors")); print("z quantiles 50/90/95/99/99.9:", np.round(ok.z.quantile([.5, .9, .95, .99, .999]).values, 1), {k: int((ok.z > k).sum()) for k in (10, 12, 14, 16, 20, 30, 50)})
