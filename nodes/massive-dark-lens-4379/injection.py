"""Could a lens of 1.3 to 1.6 Msun look like 4379409552792501376? Constrained fits at fixed piE, then injections: the event of a light lens with resampled real residuals, same fit; statistic T = chi2(best with piE = piE_light) - chi2(best). injection.py ntrial seed"""
import sys, numpy as np, pandas as pd, importlib.util; sys.dont_write_bytecode = True; nt, seed = (int(x) for x in (sys.argv[1:3] + ['400', '1'])[:2]); sys.argv = sys.argv[:1]
f = importlib.util.spec_from_file_location("V", __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "verify.py")); V = importlib.util.module_from_spec(f); f.loader.exec_module(V); from scipy.optimize import least_squares
A = V.A_; J = V.best(lambda q: np.r_[V.pos(q), V.light(q)], (.2,)); k = np.abs(V.light(J.x)) < 5; V.tg, V.mg, V.eg = V.tg[k], V.mg[k], V.eg[k]; V.Pg = V.sun(V.tg); A["e"] = A["e"] * np.sqrt((V.pos(J.x) ** 2).sum() / (len(A["t"]) - 6)); V.eg = V.eg * np.sqrt((V.light(J.x) ** 2).sum() / (len(V.tg) - 6))
z = pd.read_csv(V.DAT + "asassn.csv.gz"); z = z[z.series.str.startswith("ASAS-SN V") & z.star.notna() & (z.star.abs() < 700)]; cam = pd.get_dummies(z.camera).values.astype(float); cam = cam[:, cam.sum(0) > 8]; z = z[cam.sum(1) > 0]; cam = cam[cam.sum(1) > 0]; ta, ya = z.t.values, z.star.values.astype(float); Pa = V.sun(ta); sa = 1 / np.sqrt(np.minimum(z.n.values, 4)); la = lambda q: 2500 * np.log10(1 + .95 * (10 ** (V.dm(q, ta, Pa) / 2500) - 1))
LG = None                                                                              # whitening matrix of G when the source may drift
def drift(sig):
    """Allow a slow drift of the source in G: Legendre terms of order 1 to 3 over 2014.5 to 2020.1 with Gaussian amplitudes sig [mmag], level free."""
    x = (V.tg + .2) / 2.8; B = np.column_stack([1e4 * np.ones_like(x)] + [s_ * np.polynomial.Legendre.basis(k + 1)(x) for k, s_ in enumerate(sig)]); return np.linalg.inv(np.linalg.cholesky(np.diag(V.eg ** 2) + B @ B.T))
def lev(y, s): W = cam / s[:, None] ** 2; return (y - cam @ ((W * y[:, None]).sum(0) / W.sum(0))) / s
v = lev(ya + la(J.x), sa); sa = sa * 1.4826 * np.median(np.abs(v)); ka = np.abs(lev(ya + la(J.x), sa)) < 4; ta, ya, sa, cam = ta[ka], ya[ka], sa[ka], cam[ka]; Pa = V.sun(ta)
Q = V.tail(V.ztf(), V.S_ID); Tt, Ty, Te, Tb = Q.T; PT = V.sun(Tt); fi = Tt < 1.4; Cz = np.diag(Te ** 2) + 16 * (np.equal.outer(Tb, Tb) & np.equal.outer(fi, fi)); Lz = np.linalg.cholesky(np.linalg.inv(Cz)).T
def res(q, w, mg, ya, Ty):
    X = np.column_stack([V.X5, V.shift(q)]) / A["e"][:, None]; b = np.linalg.lstsq(X, w / A["e"], rcond=None)[0]; r = w / A["e"] - X @ b
    if b[-1] < 0: r = r + 3
    y = mg + V.dm(q, V.tg, V.Pg); return np.r_[r, LG @ y if LG is not None else (y - np.average(y, weights=V.eg ** -2)) / V.eg, lev(ya + la(q), sa), Lz @ (Ty - V.dm(q, Tt, PT))], b
full = lambda x, p=None: np.r_[x[:3], (p if p is not None else x[4]) * np.array([np.sin(x[3]), np.cos(x[3])])]
def fit(D, p=None, x0=None, hs=(-2.6, -1., .6, 2.)):
    best = None
    for h in ([x0[3]] if x0 is not None else []) + list(hs):
        for sg in (1, -1) if x0 is None else (1,):
            s = np.r_[(J.x[:3] * [1, 1, sg] if x0 is None else x0[:3]), h, *([] if p is not None else [.1])]; r = least_squares(lambda x: res(full(x, p), *D)[0], s, x_scale=[.02, .1, .1, .5] + ([] if p is not None else [.05]), bounds=([-.2, -3, -3, -9] + ([] if p is not None else [0.]), [.6, 0, 3, 9] + ([] if p is not None else [1.])), max_nfev=60)
            if best is None or r.cost < best.cost: best = r
    return best
D0 = (A["w"], V.mg, ya, Ty); b0 = fit(D0); th0 = lambda r, p=None: res(full(r.x, p), *D0)[1][-1]; print("best chi2 %.1f at piE %.3f M %.2f" % (2 * b0.cost, b0.x[4], th0(b0) / 8.144 / b0.x[4])); G = {}
for p in (.03, .06, .1, .14, .155, .18, .21, .24, .27, .3): G[p] = fit(D0, p); print("piE %.2f M %.2f: chi2 worse by %.1f" % (p, th0(G[p], p) / 8.144 / p, 2 * (G[p].cost - b0.cost)), "(positions, G, ASAS-SN, ZTF: %s)" % " ".join("%.1f" % x for x in np.diff(np.r_[0, np.cumsum(res(full(G[p].x, p), *D0)[0] ** 2 - res(full(b0.x), *D0)[0] ** 2)[np.cumsum([len(A["t"]), len(V.tg), len(ta), len(Tt)]) - 1]])), flush=True)
if nt:
    g = np.random.default_rng(seed); r0 = res(full(b0.x), *D0)[0]; n1, n2, n3 = len(A["t"]), len(V.tg), len(ta); ra, rg, rs = r0[:n1] / np.std(r0[:n1]), r0[n1:n1 + n2] / np.std(r0[n1:n1 + n2]), r0[n1 + n2:n1 + n2 + n3]
    for p in (.27, .24, .18, .155):
        q = full(G.get(p, None).x if p in G else fit(D0, p).x, p); b = res(q, *D0)[1]; obs = 2 * (fit(D0, p).cost - b0.cost); T, P = [], []
        for i in range(nt):
            D = (np.column_stack([V.X5, V.shift(q)]) @ b + A["e"] * g.choice(ra, n1) * g.choice([-1, 1], n1), -V.dm(q, V.tg, V.Pg) + V.eg * g.choice(rg, n2), -la(q) + sa * g.choice(rs, n3), V.dm(q, Tt, PT) + np.linalg.solve(Lz, g.normal(size=len(Tt)))); x0 = G[p].x if p in G else None; a = fit(D, None, None if x0 is None else np.r_[x0, p], (-2.6, .6)); c = fit(D, p, x0, ()); T.append(max(2 * (c.cost - a.cost), 0)); P.append(a.x[4])
        T, P = np.array(T), np.array(P); print("true piE %.2f (M %.2f): observed T %.1f; fitted parallax at or below the real one in %d of %d injections; T also at least as large in %d; T median %.1f, 95%% %.1f; recovered piE %.3f +- %.3f" % (p, b[-1] / 8.144 / p, obs, (P <= b0.x[4]).sum(), nt, ((T >= obs) & (P < p)).sum(), np.median(T), np.quantile(T, .95), P.mean(), P.std()), flush=True)
visits = [t for t in A["t"] if -.6 < t < .9]; e0, g0 = A["e"].copy(), V.eg.copy(); H_ = []
for t in visits:                                                                     # leave out one visit near the event, in positions and in G
    A["e"] = np.where(np.abs(A["t"] - t) < .003, 1e3, e0); V.eg = np.where(np.abs(V.tg - t) < .003, 1e4, g0); a = fit(D0, None, np.r_[b0.x], (-2.6, .6)); c = fit(D0, .24, G[.24].x, ()); H_.append((2017.5 + t, a.x[4], 2 * (c.cost - a.cost)))
A["e"], V.eg = e0, g0; print("leave one visit out: best piE %.3f to %.3f; chi2 loss of piE 0.24 (M 1.5) %.1f to %.1f;" % (min(h[1] for h in H_), max(h[1] for h in H_), min(h[2] for h in H_), max(h[2] for h in H_)), " ".join("%.2f:%.1f" % (h[0], h[2]) for h in H_))
# ---------- slow drift of the source ----------
from concurrent.futures import ThreadPoolExecutor
import io, time, zipfile, requests
def coef(t, y, e):
    k = np.isfinite(t * y * e)
    for _ in range(4): x = (t + .2) / 2.8; X = np.column_stack([np.polynomial.Legendre.basis(j)(x) for j in range(4)]) / e[:, None]; c = np.linalg.lstsq(X[k], (y / e)[k], rcond=None)[0]; r = y / e - X @ c; sc = 1.4826 * np.median(np.abs(r[k])); k = np.isfinite(r) & (np.abs(r) < 5 * sc)
    return c[1:], np.sqrt(np.diag(np.linalg.inv(X[k].T @ X[k])))[1:] * sc
def star(s):
    for i in range(5):
        try: z_ = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content)); p_ = pd.read_csv(io.BytesIO(z_.read(z_.namelist()[0])), low_memory=False); break
        except (requests.RequestException, zipfile.BadZipFile): time.sleep(4 * 2 ** i)
    n_ = lambda c: pd.to_numeric(p_[c], errors="coerce").values; t = n_("g_obs_time"); return coef(t / 365.25 - 7.5 if np.nanmedian(t) < 1e5 else t / V.YR - 7.5, 1e3 * n_("g_mag"), np.hypot(1085.7 / n_("g_flux_over_error"), 1.5))
with ThreadPoolExecutor(2) as ex: R = list(ex.map(star, pd.read_csv(V.DAT + "similar.csv").source_id))
C, Ec = np.array([r[0] for r in R]), np.array([r[1] for r in R]); rob = 1.4826 * np.median(np.abs(C), 0); SG = np.maximum(rob, .3); print("slow drift of %d stars of like colour and brightness in Gaia G, Legendre terms 1 to 3 [mmag]: robust scatter %s (measurement error %s), 90%% below %s" % (len(C), np.round(rob, 1), np.round(np.median(Ec, 0), 1), np.round(np.quantile(np.abs(C), .9, axis=0), 1)))
o_ = V.ztf(); x_ = o_[o_.sid == V.S_ID]
for f in ("zg", "zr"):
    a_ = x_[(x_.f == f) & (x_.t > 1.5) & (np.abs(x_.y) < 100)]; yr = np.floor(a_.t + .5) + 2017; m_ = a_.groupby(yr).y.agg(["median", "size"]); sc = 1.4826 * np.median(np.abs(a_.y - a_.y.median())); print("source after the event, ZTF %s yearly medians [mmag]:" % f[1], " ".join("%d:%+.1f+-%.1f" % (i, r_["median"], 1.25 * sc / r_["size"] ** .5) for i, r_ in m_.iterrows() if r_["size"] > 5))
for lab, sig in (("like the similar stars", SG), ("three times that", 3 * SG), ("any (free cubic)", np.full(3, 1e3))):
    LG = drift(sig); a = fit(D0, None, b0.x, (-2.6, .6)); th_ = res(full(a.x), *D0)[1][-1]; print("drift %s: best M %.1f; chi2 loss" % (lab, th_ / 8.144 / max(a.x[4], 1e-3)), ", ".join("M %.1f: %.1f" % (th0(G[p], p) / 8.144 / p, 2 * (fit(D0, p, G[p].x, (-2.6, .6)).cost - a.cost)) for p in (.27, .24, .21, .18, .14)), flush=True)
