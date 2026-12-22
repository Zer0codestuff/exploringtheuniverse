"""Light of the lens in the raw Gaia windows: win_fit.py source_id [mu_e mu_n t0] (lens minus source, mas/yr).
Each 18-sample profile = A [L + c L' + q/2 L'' + k L'''/6] + bg, L learned per field of view, row and strip from matched reference stars. q (mas^2) is the excess along-scan variance: a second light source of flux fraction f at along-scan offset D adds f(1-f) D^2.
q is corrected by the mean q of the reference stars in the same visit and field of view (leave-one-out for the references themselves), and the same fit is run on every reference star as the null."""
import sys, os, glob, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing", R + "/programs/dynamics"]
import ephem
from epimg_fit import val, der, der2, basis, NB
O = R + "/data/lensing/win"; sid = int(sys.argv[1]); mu = np.array([float(x) for x in sys.argv[2:4]]) if len(sys.argv) > 3 else np.array([-19.9 * np.sin(1.53), -19.9 * np.cos(1.53)]); T0 = float(sys.argv[4]) if len(sys.argv) > 4 else -.45
def load(s):
    z = np.load(f"{O}/{s}.npz"); m, x, y = z["m"], z["x"], z["y"]
    if len(m) == 0: return None
    y = y - m[:, 4:5]; pk = y.argmax(1); ok = (pk > 4) & (pk < 13) & (y.max(1) > 0) & (m[:, 5] == 0); y, x, m, pk = y[ok], x[ok], m[ok], pk[ok]; w = np.abs(np.arange(18)[None] - pk[:, None]) < 3; v = np.clip(y, 0, None) * w
    return dict(sid=np.full(len(m), s), t=(ephem.tcb(z["tid"][ok]) - ephem.TREF) / ephem.YR, th=m[:, 3], K=((m[:, 0] - 1) * 63 + (m[:, 1] - 1) * 9 + m[:, 2] - 1).astype(int), fov=m[:, 0].astype(int), strip=m[:, 2].astype(int), x=x, y=y, x0=(x * v).sum(1) / v.sum(1), A=y.sum(1), v=np.maximum(y, 0) + 2 * m[:, 4:5] + 60.)
F = pd.read_csv(f"{O}/ref_{sid}.csv").source_id.tolist(); D = [load(s) for s in [sid] + F if os.path.exists(f"{O}/{s}.npz")]; D = [d for d in D if d is not None and len(d["t"]) > 100]; Z = {k: np.concatenate([d[k] for d in D]) for k in D[0]}; isT = Z["sid"] == sid; print(len(D) - 1, "references", (~isT).sum(), "windows; target", isT.sum(), "windows")
C = np.zeros((126, NB)); good = np.ones(len(isT), bool)
for it in range(7):
    u = Z["x"] - Z["x0"][:, None]; Y = Z["y"] / Z["A"][:, None]; W = Z["A"][:, None] ** 2 / (Z["v"] + (.003 * Z["A"][:, None]) ** 2)
    for q in np.unique(Z["K"]):
        i = np.where((Z["K"] == q) & good & ~isT)[0]
        if len(i) < 60: C[q] = 0; continue
        b = basis(u[i]).reshape(-1, NB); w = W[i].ravel(); C[q] = np.linalg.solve((b * w[:, None]).T @ b + 1e-4 * w.mean() * np.eye(NB), (b * w[:, None]).T @ Y[i].ravel())
    c = C[Z["K"]]; L, d1 = val(c, u), der(c, u); M = np.stack([L, d1, np.ones_like(L) * .01], -1); N = np.einsum("nij,nik,ni->njk", M, M, W) + 1e-9 * np.eye(3); p = np.linalg.solve(N, np.einsum("nij,ni,ni->nj", M, W, Y)[..., None])[..., 0]; Z["x0"] -= np.clip(p[:, 1], -20, 20); Z["A"] *= np.clip(p[:, 0], .8, 1.2); r = np.sqrt((((Y - (M @ p[..., None])[..., 0]) ** 2 * W)).mean(1)); have = np.abs(c).sum(1) > 0; good = have & (r < 3 * np.median(r[have]))
def moments(y, x, x0, A, v, K, inj=None):
    """q and its error per window; inj = (f, D) adds a second source of flux fraction f at offset D (mas) before the centre and amplitude are fitted again."""
    c = C[K]; x0 = x0.copy(); A = A.copy()
    if inj is not None: f, D = inj; y = (1 - f) * y + f * A[:, None] * val(c, x - x0[:, None] - D[:, None])
    for it in range(4 if inj is not None else 1):
        u = x - x0[:, None]; Y = y / A[:, None]; W = A[:, None] ** 2 / (v + (.003 * A[:, None]) ** 2); L = val(c, u); d3 = (der2(c, u + 8) - der2(c, u - 8)) / 16; M = np.stack([L, der(c, u), der2(c, u) / 2 * 1e3, d3 / 6 * 1e5, np.ones_like(L) * .01], -1); Ni = np.linalg.pinv(np.einsum("nij,nik,ni->njk", M, M, W) + 1e-9 * np.eye(5)); p = np.einsum("nij,nj->ni", Ni, np.einsum("nij,ni,ni->nj", M, W, Y))
        if inj is not None and it < 3: x0 -= np.clip(p[:, 1] / p[:, 0], -20, 20); A *= p[:, 0]
    return 1e3 * p[:, 2] / p[:, 0], 1e3 * np.sqrt(Ni[:, 2, 2])
Z["q"], Z["eq"] = moments(*[Z[k] for k in ("y", "x", "x0", "A", "v", "K")])
d = pd.DataFrame({k: Z[k] for k in ("sid", "t", "th", "K", "fov", "strip", "q", "eq", "A")})[good & np.isfinite(Z["q"]) & np.isfinite(Z["eq"])]; d = d[np.abs(d.q - d.q.median()) < 6 * 1.4826 * np.median(np.abs(d.q - d.q.median()))]
km = d.groupby("K").q.median(); d["q"] -= d.K.map(km); d["w"] = 1 / (d["eq"] ** 2 + 30. ** 2); d["qw"] = d.q * d.w
g = d.groupby(["sid", "fov", d.t.mul(365.25 * 4).round().astype(int)]); V = g.agg(qw=("qw", "sum"), w=("w", "sum"), t=("t", "mean"), th=("th", "mean"), n=("q", "size")).reset_index(names=["sid", "fov", "e"]); V["q"] = V.qw / V.w; V = V[V.n >= 4]; g = V.groupby(["fov", "e"]); V["m"] = (g.q.transform("sum") - V.q) / (g.q.transform("size") - 1).clip(1); V["nr"] = g.q.transform("size") - 1; NV = os.environ.get("NOVIS"); V["m"] = 0. if NV else V.m; V = V[V.nr >= (0 if NV else 3)]; V["y"] = V.q - V.m   # NOVIS=1: no visit correction (few or distant references)
def fit(x, mu, t0=T0):
    S, Co = np.sin(x.th), np.cos(x.th); D2 = ((x.t - t0) * (mu[0] * S + mu[1] * Co)) ** 2; X = np.array([D2, np.ones(len(x)), np.sin(2 * x.th), np.cos(2 * x.th)]).T; y = x.y.values; k = np.ones(len(y), bool)
    for _ in range(4): b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; s = 1.4826 * np.median(np.abs(r[k])); k = np.abs(r) < 4 * s
    cv = np.linalg.pinv(X[k].T @ X[k]) * r[k].var(ddof=4); return b[0], np.sqrt(cv[0, 0]), s, k.sum(), D2.max()
def inject(s, f, mu, t0=T0):
    """Injection into the raw windows of star s, through the same chain (visit means of the other stars unchanged)."""
    i = np.where((Z["sid"] == s) & good & np.isfinite(Z["q"]))[0]; D = (Z["t"][i] - t0) * (mu[0] * np.sin(Z["th"][i]) + mu[1] * np.cos(Z["th"][i])); q, e = moments(*[Z[k][i] for k in ("y", "x", "x0", "A", "v", "K")], inj=(f, D)); x = pd.DataFrame(dict(q=q, eq=e, K=Z["K"][i], fov=Z["fov"][i], t=Z["t"][i])); x["q"] -= x.K.map(km); x = x[np.abs(x.q - x.q.median()) < 6 * 1.4826 * np.median(np.abs(x.q - x.q.median()))]; x["w"] = 1 / (x["eq"] ** 2 + 900); x["qw"] = x.q * x.w; h = x.groupby(["fov", x.t.mul(365.25 * 4).round().astype(int)])[["qw", "w"]].sum(); h = (h.qw / h.w).rename("qi"); y = V[V.sid == s].set_index(["fov", "e"]).join(h.rename_axis(["fov", "e"]), how="inner"); y["y"] = y.qi - y.m; return fit(y, mu, t0)[0]
if __name__ == "__main__":
    V.to_parquet(f"{O}/V_{sid}.parquet")
    a = fit(V[V.sid == sid], mu); N_ = np.array([fit(x, mu)[:2] for s, x in V[V.sid != sid].groupby("sid") if len(x) > 30]); print("target: visits %d, scatter of q %.1f mas^2, largest D^2 %.0f" % (a[3], a[2], a[4])); print("flux fraction f(1-f) = %.4f +- %.4f (formal); references: median %.4f, scatter (68%%) %.4f, n %d, fraction above target %.3f" % (a[0], a[1], np.median(N_[:, 0]), (np.quantile(N_[:, 0], .84) - np.quantile(N_[:, 0], .16)) / 2, len(N_), (N_[:, 0] > a[0]).mean()))
    for n, m2, t0 in (("neighbour companion", np.array([-24.8, 4.0]), -.54), ("mu 14", mu * .7, T0), ("mu 26", mu * 1.3, T0)): a = fit(V[V.sid == sid], m2, t0); N_ = np.array([fit(x, m2, t0)[0] for s, x in V[V.sid != sid].groupby("sid") if len(x) > 30]); print("%-20s f %.4f +- %.4f, reference scatter %.4f" % (n, a[0], a[1], (np.quantile(N_, .84) - np.quantile(N_, .16)) / 2))
    B = [x for x in V[V.sid != sid].sid.value_counts().index if (V.sid == x).sum() > 30][:12]
    for f in (.005, .01, .02, .05): z = [inject(s, f, mu) - fit(V[V.sid == s], mu)[0] for s in [sid] + B]; print("injected f %.3f: recovered (minus the uninjected value) target %.4f, references %.4f +- %.4f" % (f, z[0], np.mean(z[1:]), np.std(z[1:])))
