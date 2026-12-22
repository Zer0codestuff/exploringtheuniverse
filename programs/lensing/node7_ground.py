"""Nightly ground-based light curves of the node: residual magnitude after the per-exposure median of the comparison stars, star and comparison stars side by side -> data/ground.csv.gz (series, camera, t, star, c00, c01, ...)."""
import sys, json; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]
import numpy as np, pandas as pd, indep_fit as I
O = "nodes/position-led-microlensing-dr4/data/"; R = []; sh = []
def add(s, T, lab, share=1.):
    P = pd.DataFrame(T); P = P[P[s].notna()]; P = P.loc[:, P.notna().mean() > (.5 if lab[0] == "A" else .4)]; P = P[[s] + [c for c in P if c != s]]; cam = P.index.get_level_values(0).values.astype(str); M = P.values * 1e3
    for c in np.unique(cam): k = cam == c; M[k] -= np.nanmedian(M[k], 0)
    if M.shape[1] > 3: cm = np.nanmedian(M[:, 1:], 1); M = M - np.where(np.isfinite(cm), cm, 0)[:, None]
    d = pd.DataFrame(M, columns=["star"] + ["c%02d" % i for i in range(M.shape[1] - 1)]); d["t"] = P.index.get_level_values(1).values; d["camera"] = cam; d["night"] = d.t.round(); g = d.groupby(["camera", "night"]); o = g.median(); o["n"] = g.size(); o["t"] = (o.t / 365.25).round(5); o = o.round(1).assign(t=o.t).reset_index().drop(columns="night"); o.insert(0, "series", lab); o.insert(0, "source_id", s); R.append(o); sh.append((s, lab, round(share, 3), len(o), M.shape[1] - 1))
for s in (5913863963069914368, 4048964900863796992, 1784457073519965824, 1995583578305878528, 2934883545734923392):
    o = f"data/lensing/indep/{s}"; g = pd.read_csv(o + "/stars.csv").set_index("source_id"); t = g.loc[s]; V = t.gm + .0270 - .0142 * t.col + .2156 * t.col ** 2 - .0143 * t.col ** 3; gg = V + .35 * (t.col - .3) + .02
    for b, ex in (("V", V), ("g", gg)):
        T = I.asn(o, b)
        if s in T: add(s, T, "ASAS-SN " + b, float(np.clip(10 ** (-.4 * (ex - T[s].median())), .05, 1)))
    for b in ("zg", "zr"):
        T = I.ztf(o, b)
        if s in T: add(s, T, "ZTF " + b[1])
S = 1823388856154896768; J = json.load(open("data/lensing/known/ztf_1823.json"))
for b in ("zg", "zr"):
    z = [pd.Series(np.array([q["mag"] for q in v["lc"]]), pd.MultiIndex.from_arrays([[k[:3]] * len(v["lc"]), [q["mjd"] - 57936.375 for q in v["lc"]]])) for k, v in J.items() if v["meta"]["filter"] == b]; add(S, {S: pd.concat(z).groupby(level=[0, 1]).mean()}, "ZTF " + b[1])
d = pd.concat(R); d.to_csv(O + "ground.csv.gz", index=False); pd.DataFrame(sh, columns="source_id series share nights comparison_stars".split()).to_csv(O + "ground_series.csv", index=False); print(pd.DataFrame(sh).to_string()); print(len(d))
