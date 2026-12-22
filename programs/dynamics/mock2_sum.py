"""Summary of the second mock suite: bias, scatter and interval coverage of gamma and of the ratio low/control."""
import glob, numpy as np, pandas as pd
d = pd.concat([pd.read_parquet(f) for f in glob.glob("data/dynamics/mock6/*_%s.parquet" % (__import__("sys").argv[1] if len(__import__("sys").argv) > 1 else "0.0"))]).drop_duplicates(["case", "lev", "seed", "bin"]); o = []
for (lev, case), g in d.groupby(["lev", "case"]):
    a, c = g[g.bin == 0].set_index("seed"), g[g.bin == 4].set_index("seed"); r = dict(lev=lev, case=case, k=len(a), n=a.n.mean(), truth=a.truth.mean())
    for t, (m, l, h) in dict(free=("gamma", "lo", "hi"), tied=("tg", "tlo", "thi")).items():
        R = a[m] / c[m]; s = R * np.hypot((a[h] - a[l]) / 2 / a[m], (c[h] - c[l]) / 2 / c[m]); T = a.truth; r.update({t + "_low": a[m].mean(), t + "_ctl": c[m].mean(), t + "_R": R.mean(), t + "_sd": R.std(), t + "_err": s.mean(), t + "_bias": (R - T).mean(), t + "_cov68": ((R - T).abs() < s).mean(), t + "_cov95": ((R - T).abs() < 1.96 * s).mean()})
    o.append(r)
pd.set_option("display.width", 250); print(pd.DataFrame(o).round(3).to_string(index=False))

o = []
for (lev, case), g in d[d.bin == 0].groupby(["lev", "case"]):
    r = dict(lev=lev, case=case); T = float(case[0] == "M")
    for t in ("A", "tA"): e = (g[t + "hi"] - g[t + "lo"]) / 2; r.update({t: g[t].mean(), t + "_sd": g[t].std(), t + "_err": e.mean(), t + "_cov68": ((g[t] - T).abs() < e).mean(), t + "_cov95": ((g[t] - T).abs() < 1.96 * e).mean(), t + "_dlnL": g[t + "dl"].mean(), t + "_wrong": (g[t + "dl"] * (1 if T else -1) < 0).mean(), t + "K": g[t + "K"].mean()})
    o.append(r)
print(pd.DataFrame(o).round(3).to_string(index=False))
