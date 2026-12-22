"""Could a lens of 1.3 to 1.6 Msun look like 4379409552792501376? Constrained fits at fixed piE, then injections: the event of a light lens with resampled real residuals, same fit; statistic T = chi2(best with piE = piE_light) - chi2(best). injection.py ntrial seed"""
import sys, numpy as np, pandas as pd, importlib.util; sys.dont_write_bytecode = True; nt, seed = (int(x) for x in (sys.argv[1:3] + ['400', '1'])[:2]); sys.argv = sys.argv[:1]
f = importlib.util.spec_from_file_location("V", __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "verify.py")); V = importlib.util.module_from_spec(f); f.loader.exec_module(V); from scipy.optimize import least_squares
A = V.A_; J = V.best(lambda q: np.r_[V.pos(q), V.light(q)], (.2,)); k = np.abs(V.light(J.x)) < 5; V.tg, V.mg, V.eg = V.tg[k], V.mg[k], V.eg[k]; V.Pg = V.sun(V.tg); A["e"] = A["e"] * np.sqrt((V.pos(J.x) ** 2).sum() / (len(A["t"]) - 6)); V.eg = V.eg * np.sqrt((V.light(J.x) ** 2).sum() / (len(V.tg) - 6))
z = pd.read_csv(V.DAT + "asassn.csv.gz"); z = z[z.series.str.startswith("ASAS-SN V") & z.star.notna() & (z.star.abs() < 700)]; cam = pd.get_dummies(z.camera).values.astype(float); cam = cam[:, cam.sum(0) > 8]; z = z[cam.sum(1) > 0]; cam = cam[cam.sum(1) > 0]; ta, ya = z.t.values, z.star.values.astype(float); Pa = V.sun(ta); sa = 1 / np.sqrt(np.minimum(z.n.values, 4)); la = lambda q: 2500 * np.log10(1 + .95 * (10 ** (V.dm(q, ta, Pa) / 2500) - 1))
def lev(y, s): W = cam / s[:, None] ** 2; return (y - cam @ ((W * y[:, None]).sum(0) / W.sum(0))) / s
v = lev(ya + la(J.x), sa); sa = sa * 1.4826 * np.median(np.abs(v)); ka = np.abs(lev(ya + la(J.x), sa)) < 4; ta, ya, sa, cam = ta[ka], ya[ka], sa[ka], cam[ka]; Pa = V.sun(ta)
Q = V.tail(V.ztf(), V.S_ID); Tt, Ty, Te, Tb = Q.T; PT = V.sun(Tt); fi = Tt < 1.4; Cz = np.diag(Te ** 2) + 16 * (np.equal.outer(Tb, Tb) & np.equal.outer(fi, fi)); Lz = np.linalg.cholesky(np.linalg.inv(Cz)).T
def res(q, w, mg, ya, Ty):
    X = np.column_stack([V.X5, V.shift(q)]) / A["e"][:, None]; b = np.linalg.lstsq(X, w / A["e"], rcond=None)[0]; r = w / A["e"] - X @ b
    if b[-1] < 0: r = r + 3
    y = mg + V.dm(q, V.tg, V.Pg); return np.r_[r, (y - np.average(y, weights=V.eg ** -2)) / V.eg, lev(ya + la(q), sa), Lz @ (Ty - V.dm(q, Tt, PT))], b
full = lambda x, p=None: np.r_[x[:3], (p if p is not None else x[4]) * np.array([np.sin(x[3]), np.cos(x[3])])]
def fit(D, p=None, x0=None, hs=(-2.6, -1., .6, 2.)):
    best = None
    for h in ([x0[3]] if x0 is not None else []) + list(hs):
        for sg in (1, -1) if x0 is None else (1,):
            s = np.r_[(J.x[:3] * [1, 1, sg] if x0 is None else x0[:3]), h, *([] if p is not None else [.1])]; r = least_squares(lambda x: res(full(x, p), *D)[0], s, x_scale=[.02, .1, .1, .5] + ([] if p is not None else [.05]), bounds=([-.2, -3, -3, -9] + ([] if p is not None else [0.]), [.6, 0, 3, 9] + ([] if p is not None else [1.])), max_nfev=60)
            if best is None or r.cost < best.cost: best = r
    return best
D0 = (A["w"], V.mg, ya, Ty); b0 = fit(D0); th0 = lambda r, p=None: res(full(r.x, p), *D0)[1][-1]; print("best chi2 %.1f at piE %.3f M %.2f" % (2 * b0.cost, b0.x[4], th0(b0) / 8.144 / b0.x[4])); G = {}
for p in (.03, .06, .1, .14, .18, .21, .24, .27, .3): G[p] = fit(D0, p); print("piE %.2f M %.2f: chi2 worse by %.1f" % (p, th0(G[p], p) / 8.144 / p, 2 * (G[p].cost - b0.cost)), "(positions, G, ASAS-SN, ZTF: %s)" % " ".join("%.1f" % x for x in np.diff(np.r_[0, np.cumsum(res(full(G[p].x, p), *D0)[0] ** 2 - res(full(b0.x), *D0)[0] ** 2)[np.cumsum([len(A["t"]), len(V.tg), len(ta), len(Tt)]) - 1]])), flush=True)
if nt:
    g = np.random.default_rng(seed); r0 = res(full(b0.x), *D0)[0]; n1, n2, n3 = len(A["t"]), len(V.tg), len(ta); ra, rg, rs = r0[:n1] / np.std(r0[:n1]), r0[n1:n1 + n2] / np.std(r0[n1:n1 + n2]), r0[n1 + n2:n1 + n2 + n3]
    for p in (.24, .21, .27):
        q = full(G.get(p, None).x if p in G else fit(D0, p).x, p); b = res(q, *D0)[1]; obs = 2 * (fit(D0, p).cost - b0.cost); T, P = [], []
        for i in range(nt):
            D = (np.column_stack([V.X5, V.shift(q)]) @ b + A["e"] * g.choice(ra, n1) * g.choice([-1, 1], n1), -V.dm(q, V.tg, V.Pg) + V.eg * g.choice(rg, n2), -la(q) + sa * g.choice(rs, n3), V.dm(q, Tt, PT) + np.linalg.solve(Lz, g.normal(size=len(Tt)))); x0 = G[p].x if p in G else None; a = fit(D, None, None if x0 is None else np.r_[x0, p], (-2.6, .6)); c = fit(D, p, x0, ()); T.append(max(2 * (c.cost - a.cost), 0)); P.append(a.x[4])
        T, P = np.array(T), np.array(P); print("true piE %.2f (M %.2f): observed T %.1f; %d of %d injections with T at least as large AND a smaller parallax; T median %.1f, 95%% %.1f; recovered piE %.3f +- %.3f" % (p, b[-1] / 8.144 / p, obs, ((T >= obs) & (P < p)).sum(), nt, np.median(T), np.quantile(T, .95), P.mean(), P.std()), flush=True)
visits = [t for t in A["t"] if -.6 < t < .9]; e0, g0 = A["e"].copy(), V.eg.copy(); H_ = []
for t in visits:                                                                     # leave out one visit near the event, in positions and in G
    A["e"] = np.where(np.abs(A["t"] - t) < .003, 1e3, e0); V.eg = np.where(np.abs(V.tg - t) < .003, 1e4, g0); a = fit(D0, None, np.r_[b0.x], (-2.6, .6)); c = fit(D0, .24, G[.24].x, ()); H_.append((2017.5 + t, a.x[4], 2 * (c.cost - a.cost)))
A["e"], V.eg = e0, g0; print("leave one visit out: best piE %.3f to %.3f; chi2 loss of piE 0.24 (M 1.5) %.1f to %.1f;" % (min(h[1] for h in H_), max(h[1] for h in H_), min(h[2] for h in H_), max(h[2] for h in H_)), " ".join("%.2f:%.1f" % (h[0], h[2]) for h in H_))
