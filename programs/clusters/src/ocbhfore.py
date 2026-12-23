"""Round 6 forecast: a central dark mass (fraction f of the cluster mass) in the stacked inner velocities of nearby open clusters. No real velocity is used here: only positions, magnitudes, distances. ocbhfore.py"""
import sys, numpy as np, pandas as pd
from scipy.optimize import minimize_scalar, minimize
G = 4.30091e-3; K = 4.740470463; RG = np.random.default_rng(11)
u = np.geomspace(1e-3, 300, 4000); rh = (1 + u * u) ** -2.5; I = np.r_[np.cumsum((.5 * (rh / u ** 2)[1:] + .5 * (rh / u ** 2)[:-1])[::-1] * np.diff(u)[::-1])[::-1], 0]; SB = I / rh      # point mass part of sigma^2 in G Mbh / a
sb = lambda x: np.interp(x, u, SB); ss = lambda x: 1 / 6 / np.sqrt(1 + x * x)
Q = (np.arange(14) + .5) / 14
def zgrid(R):                                                               # points along the line of sight that share the light of a Plummer sphere at projected R (units of a)
    b = np.sqrt(1 + R * R); t = np.linspace(-1.55, 1.55, 3001); c = np.cumsum(np.cos(t) ** 3); c /= c[-1]; return b[:, None] * np.tan(np.interp(Q, c, t))[None]
def sample():
    c = pd.read_parquet("data/clusters/oc/clusters.parquet"); m = pd.read_parquet("data/clusters/oc/members.parquet"); m["G"] = m.Gmag; c["dist"] = c.dist50; c = c[(c.Type.str.strip() == "o") & (c.dist < 1200) & (c.logAge50 > 7.7) & (c.CST > 5) & (c.CMDCl50 > .5) & (c.MassJ > 100)].copy(); m = m[m.ID.isin(c.ID) & (m.Prob > .3)]; n = m[(m.G < 16)].groupby("ID").size(); c["n16"] = c.ID.map(n).fillna(0); c["nall"] = c.ID.map(m.groupby("ID").size()); return c[c.n16 >= 30].reset_index(drop=True), m
def epm(g): return np.interp(g, [6, 12, 13, 14, 15, 16], [.012, .008, .008, .011, .017, .026])      # DR4 error of one component, mas/yr, own guess to be replaced by the fits
def setup(c, m):
    S = []
    for q in c.itertuples():
        x = m[(m.ID == q.ID) & (m.G < 16)]; a = q.r50pc / 1.; S.append(pd.DataFrame(dict(ID=q.ID, G=x.G.values, a=a, M=q.MassJ, e=np.hypot(K * q.dist / 1000 * epm(x.G.values), .02), cen=a * np.sqrt(.5 / q.nall + .06 ** 2))))      # 0.02 km/s: small-scale systematics; the dark mass wanders by about 0.06 a in each direction
    return pd.concat(S, ignore_index=True)
def fake(s, f, bn=.2, seg=.8, g=RG):
    n = len(s); isb = g.random(n) < bn; X = g.random(n); r = 1 / np.sqrt(X ** (-2 / 3) - 1) * np.where(isb, seg, 1.); d = g.normal(size=(n, 3)); d /= np.linalg.norm(d, axis=1)[:, None]; p = d * r[:, None]; sg = np.sqrt(G * s.M / s.a * ((1 - f) * ss(r) + f * sb(np.maximum(r, .003)))); v = g.normal(size=(n, 2)) * sg.values[:, None] + g.normal(size=(n, 2)) * s.e.values[:, None]
    k = 10 ** g.normal(-.5, .5, n) * isb; v += g.normal(size=(n, 2)) * k[:, None]; t = s.groupby("ID").ngroup().values; o = g.normal(size=(t.max() + 1, 2))[t] * (s.cen / s.a).values[:, None]; w = np.hypot(*(p[:, :2] + o).T); return w, v
def prep(R): z = zgrid(R); r = np.sqrt(R[:, None] ** 2 + z ** 2); return ss(r), sb(np.maximum(r, .05))
def ll(f, A, B, s, v, gi, ng, kf=True):
    """for each cluster the best dynamical mass on a grid; mixture with a broad part for binaries"""
    v2 = (v ** 2).sum(1)[:, None]; base = (G * s.M / s.a).values[:, None]; e2 = (s.e.values ** 2)[:, None]; L = []
    for q in MQ:
        S = q * base * ((1 - f) * A + f * B) + e2; L1 = (np.exp(-.5 * v2 / S) / S).mean(1); H = S + .8 ** 2; L2 = (np.exp(-.5 * v2 / H) / H).mean(1); H = S + 3. ** 2; L3 = (np.exp(-.5 * v2 / H) / H).mean(1); L.append(np.bincount(gi, np.log(.8 * L1 + .16 * L2 + .04 * L3), ng))
    return np.array(L)
MQ = np.geomspace(.3, 6, 16); FG = np.array([0, .003, .006, .01, .015, .02, .03, .045, .07, .1])
def prof(s, w, v): A, B = prep(w); gi = s.groupby("ID").ngroup().values; ng = gi.max() + 1; L = np.array([ll(f, A, B, s, v, gi, ng) for f in FG]); return np.log(np.exp(L - L.max((0, 1))).mean(1)) # f x cluster, marginal over the mass
if __name__ == "__main__":
    c, m = sample(); s = setup(c, m); print("clusters", len(c), "stars G < 16", len(s), "median distance", c.dist.median().round(0), "stars per cluster", c.n16.median(), "median error km/s", s.e.median().round(3), "expected dispersion km/s", np.sqrt(G * c.MassJ / c.r50pc / 6).median().round(3), "centre error / a", (s.cen / s.a).median().round(3))
    for sub, k in (("all", s.e < 9), ("error < 0.1 km/s, 60 stars", (s.e < .1) & (s.groupby("ID").G.transform("size") > 60))):
        t = s[k].reset_index(drop=True); print(sub, "stars", len(t), "clusters", t.ID.nunique())
        for f, bn, seg in ((0, .2, .8), (0, .35, .5), (.005, .2, .8), (.01, .2, .8), (.02, .2, .8), (.04, .2, .8)):
            o = []
            for j in range(6): w, v = fake(t, f, bn, seg); P = prof(t, w, v).sum(1); o.append((FG[P.argmax()], P.max() - P[0]))
            o = np.array(o); print(f"  true f {f:.3f} binaries {bn} concentration {seg}: best f {o[:, 0].mean():.3f} (scatter {o[:, 0].std():.3f}), log likelihood gain over f = 0: {o[:, 1].mean():.1f} = {np.sqrt(2*max(o[:, 1].mean(), 0)):.1f} sigma", flush=True)
