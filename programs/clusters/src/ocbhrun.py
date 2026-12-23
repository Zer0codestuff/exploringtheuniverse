"""Round 6: the stack. ocbhrun.py blind | sim | open  (protocol in LOG.md)"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F, ocbhfit as E
O = "data/clusters/r6/"; G = F.G; FG, MQ, W2 = E.FG, E.MQ, (.15, .5, 1.6, 5.); SM = .06
def load(k=None):
    s, c = pd.read_parquet(O + "stars.parquet"), pd.read_parquet(O + "clu.parquet"); c = c[(c.why == "") & (c.n > 60) & (c.e < .1) & (c.zk < .4)]; s = s[s.ID.isin(c.ID)]; s = s[k(s)] if k is not None else s; n = s.groupby("ID").ID.transform("size"); s = s[n > 25].merge(c[["ID", "nin", "dist", "age"]], on="ID").sort_values("ID", kind="stable").reset_index(drop=True); s["cen"] = np.sqrt(.5 / s.nin + SM ** 2); return s
def parts(s, fg=FG, seg=None):
    """probability of each star: dark fraction x mass factor x star x (narrow + four wide parts). Centre error and wandering soften the point mass."""
    R, v1, v2 = s.R.values, s.vb.values, s.vp.values; z = F.zgrid(R); r = np.sqrt(R[:, None] ** 2 + z ** 2); A = F.ss(r) if seg is None else np.interp(r, *seg); rs = np.sqrt(r ** 2 + 2 * s.cen.values[:, None] ** 2); B = F.sb(rs); base = (G * s.M / s.a).values[:, None]; e2 = (s.e.values ** 2)[:, None]; d2 = (v1[:, None] - s.zk.values[:, None] * z) ** 2 + v2[:, None] ** 2; P = np.empty((len(fg), len(MQ), len(s), 5), "f4")
    for i, f in enumerate(fg):
        for j, q in enumerate(MQ):
            S = q * base * ((1 - f) * A + f * B) + e2
            for k, x in enumerate((0.,) + W2): H = S + x * x; P[i, j, :, k] = (np.exp(-.5 * d2 / H) / H).mean(1)
    return P
def gid(s): return s.groupby("ID").ngroup().values
def fake(s, f, b, h, q, seed, seg=None):
    """same stars and positions, new velocities: narrow part from the model, wide parts with the fitted shares; the dark mass sits off the assumed centre"""
    g = np.random.default_rng(seed); n = len(s); gi = gid(s); t = s.copy(); o = g.normal(size=(gi.max() + 1, 3))[gi] * s.cen.values[:, None]; Z = F.zgrid(s.R.values); z = Z[np.arange(n), g.integers(0, Z.shape[1], n)]; x, y = s.R * np.cos(s.th), s.R * np.sin(s.th); r = np.sqrt(s.R ** 2 + z ** 2).values; rd = np.sqrt((x - o[:, 0]) ** 2 + (y - o[:, 1]) ** 2 + (z - o[:, 2]) ** 2).values; A = F.ss(r) if seg is None else np.interp(r, *seg); S = q[gi] * G * s.M.values / s.a.values * ((1 - f) * A + f * F.sb(np.maximum(rd, .003))) + s.e.values ** 2; k = np.digitize(s.R, E.RB) - 1; w = g.random(n) < b[k]; S = S + w * np.array(W2)[g.choice(4, n, p=h / h.sum())] ** 2; v = g.normal(size=(n, 2)) * np.sqrt(S)[:, None]; t["vb"], t["vp"] = v[:, 0] + s.zk * z, v[:, 1]; return t
def fit(s, fg=FG, seg=None): return E.scan(parts(s, fg, seg), s.R.values, gid(s), True)
def ln(o): return np.array([x[0] for x in o])
def state(s, o): q = np.exp(np.log(MQ) @ o[3]); return o[1], o[2].astype(float), q
if __name__ == "__main__":
    m = sys.argv[1]; s = load(); print("clusters", s.ID.nunique(), "stars", len(s), "inside 0.25", (s.R < .25).sum(), flush=True)
    if m == "blind":                                                        # nothing about f is printed; radii below 0.25 are not shown
        o = fit(s, np.array([0.]))[0]; b, h, q = state(s, o); np.savez(O + "state0.npz", b=b, h=h, q=q); print("share of wide part by radius", dict(zip([f"{a:g}-{c:g}" for a, c in zip(E.RB[:-1], E.RB[1:])], b.round(2)))); print("weights of the widths", dict(zip(W2, h.round(2)))); print("dynamical over Jacobi mass quantiles", np.percentile(q, [10, 25, 50, 75, 90]).round(2))
        S = [fake(s, 0., b, h, q, k) for k in range(20)]; sc = lambda t: np.hypot(t.vb, t.vp) / np.sqrt(q[gid(s)] * G * s.M / s.a / 6)
        for lo, hi in ((.25, .45), (.45, .8), (.8, 1.4), (1.4, 2.5), (2.5, 6)): k = s.R.between(lo, hi); d = lambda t: [np.percentile(sc(t)[k], p) for p in (16, 40, 60, 84)]; x = np.array(d(s)); y = np.array([d(t) for t in S]); print(f"R {lo}-{hi}: n {k.sum()} speed quantiles 16/40/60/84 over model: {np.round(x / y.mean(0), 3)} +- {np.round(y.std(0) / y.mean(0), 3)}")
