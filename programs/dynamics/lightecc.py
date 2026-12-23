"""Step 5: eccentricities of companions that are dark in both versions of the light test, against mass, matched in period and host mass (GAMS sample and my own fits)"""
import numpy as np, pandas as pd
O = "data/dynamics/light/"; g = np.random.default_rng(3)
def load(n): a, b = pd.read_parquet(O + n + "_open.parquet"), pd.read_parquet(O + n + "_open_B.parquet"); a["pB"] = a.source_id.map(b.set_index("source_id").pdark); a["LB"] = a.source_id.map((b.L0 - b.Lw).groupby(b.source_id).first()); a["LA"] = a.L0 - a.Lw; return a
def perm(e, h, s, n=20000):
    """one-sided p of a higher mean e of h, permuting within strata s"""
    e = e - pd.Series(e).groupby(s).transform("mean").values; o = e[h].mean(); I = [np.flatnonzero(s == k) for k in np.unique(s)]; c = 0
    for _ in range(n):
        x = h.copy()
        for i in I: x[i] = h[g.permutation(i)]
        c += e[x].mean() >= o - 1e-12
    return (c + 1) / (n + 1)
if __name__ == "__main__":
    for nm in ("gams", "mine"):
        d = load(nm); d = d[d.P.between(3, 30)] if nm == "mine" else d; k = (d.L0 - d[["Ls", "Lp", "Lw"]].max(axis=1) > 0) if False else None
        # below 0.7 Msun no bin shares were computed: all GAMS stars there passed the calibration (dark 0.9); use the likelihoods with even priors
        w = lambda p: 1 / (1 + np.exp(-np.clip(p, -50, 50))); d["qA"] = d.pdark.fillna(pd.Series(w(d.LA), d.index)); d["qB"] = d.pB.fillna(pd.Series(w(d.LB), d.index)); d["ok"] = (d.qA > .8) & (d.qB > .8); d["no"] = (d.qA < .2) & (d.qB < .2)
        print("==", nm, len(d))
        for lo, hi in ((.5, .6), (.6, .7), (.7, .8), (.8, .95), (.95, 1.1), (1.1, 1.2), (.95, 1.2), (1.2, 1.4), (1.4, 2.5)): x = d[d.m2.between(lo, hi)]; y = x[x.ok]; z = x[x.no]; print(f"{lo}-{hi}: all {len(x)} e {x.e.median():.2f} | dark {len(y)} median e {y.e.median():.2f} mean {y.e.mean():.2f} +- {y.e.std()/max(len(y),1)**.5:.2f} share<0.15 {(y.e<.15).mean():.2f} host {y.M1.median():.2f} P {y.P.median():.1f} | not dark {len(z)} e {z.e.median():.2f}")
        u = d[d.ok & (d.m2.between(.55, .75) | d.m2.between(.95, 1.2))].reset_index(drop=True); h = (u.m2 >= .95).values
        if h.sum() < 4: print("too few"); 
        s = pd.qcut(u.P, 4 if nm == "gams" else 2, labels=False).values * 10 + pd.qcut(u.M1, 4 if nm == "gams" else 2, labels=False).values; print(f"heavy {h.sum()} vs {(~h).sum()}: mean e {u.e[h].mean():.3f} vs {u.e[~h].mean():.3f}, p {perm(u.e.values, h, np.zeros(len(u))):.5f}, matched in P and host {perm(u.e.values, h, s):.5f}")
        d[["source_id", "qA", "qB"]].to_parquet(O + nm + "_q.parquet")
    d = load("gams"); x = d[d.m2.between(1.2, 2.5)]; print("A > 0.72 by 2 sigma:", (x.A - 2 * x.sA > .72).mean(), (x.A > .72).mean(), "min A", x.A.min(), "median", x.A.median(), "M1", x.M1.median()); x = d[d.m2.between(.9, 1.2)]; print("0.9-1.2: A>.64", (x.A > .64).mean(), (x.A > .72).mean())
