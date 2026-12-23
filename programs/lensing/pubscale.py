"""Is theta_E of the published events smaller than the Galactic model says? One factor s: true theta_E = s x forecast median x log-normal(forecast width), measured with the pull width found by injection. Same likelihood on the injected events (truth s = 1, width 0) calibrates the method."""
import numpy as np, pandas as pd
d = pd.read_parquet("data/lensing/long/pub/why.parquet"); i = pd.read_csv("data/lensing/long/inj_0.csv"); d["sL"] = .5 * np.log(d.th84 / d.th16).clip(lower=.05); d = d[d.th50.notna() & (d.gm < 18) & (d.e_n > 0) & (d.e_n < .6)]; S = np.geomspace(.3, 2, 120); z = np.random.default_rng(3).normal(size=400)
def fit(x, th, e, m, w, out=.05):
    L = np.array([np.log((1 - out) * np.mean(np.exp(-.5 * ((th[:, None] - s * m[:, None] * np.exp(w[:, None] * z)) / e[:, None]) ** 2), axis=1) / e + out / 5).sum() for s in S]); p = np.exp(L - L.max()); c = np.cumsum(p) / p.sum(); return "%.2f (%.2f to %.2f)" % tuple(np.interp([.5, .16, .84], c, S))
i = i[(i.gm < 18) & (i.e_n < .6)]
for k in (1.3, 1.6):
    print("errors x", k)
    for lab, q in (("all", slice(None)),):
        for c in ("n", "v"):
            a = d[(d["e_" + c] < .6) & (d["e_" + c] > 0)]; b = i[(i["e_" + c] < .6) & (i["e_" + c] > 0)]; print("  fit", {"n": "no blend", "v": "free blend"}[c], "| injected", len(b), fit(b, b["th_" + c].values, k * b["e_" + c].values, b.thE.values, np.full(len(b), .02)), "| real", len(a), fit(a, a["th_" + c].values, k * a["e_" + c].values, a.th50.values, a.sL.values))
        for lab, lo, hi in (("source share > 0.95", .95, 9), ("source share < 0.95", 0, .95)):
            a = d[d.fs.between(lo, hi)]; b = i[i.fs.between(lo, hi)]; print("  no blend,", lab, "| injected", len(b), fit(b, b.th_n.values, k * b.e_n.values, b.thE.values, np.full(len(b), .02)), "| real", len(a), fit(a, a.th_n.values, k * a.e_n.values, a.th50.values, a.sL.values))
b = d[(d.piE_use == "gauss") | (d.piE_use == "chain")]; print("only events with published piE:", len(b), fit(b, b.th_n.values, 1.3 * b.e_n.values, b.th50.values, b.sL.values))
