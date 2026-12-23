"""Round 6: attack on the signal of the small clusters. ocbhsmall.py"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F, ocbhfit as E, ocbhrun as U
s = U.load(); n = s.groupby("ID").ID.transform("size"); med = s.groupby("ID").size().median(); t = s[n <= med].reset_index(drop=True); FG = np.array([0, .01, .02, .04, .07, .11, .16, .25, .4])
def go(t, mq): E.MQ = U.MQ = mq; o = U.fit(t, FG); return o, U.ln(o)
for nm, mq in (("grid 0.3 to 6", np.geomspace(.3, 6, 14)), ("grid 0.1 to 40", np.geomspace(.1, 40, 20))):
    o, l = go(t, mq); q = np.exp(np.log(mq) @ o[0][3]); print(nm, "lnL", np.round(l - l.max(), 1), "mass factor quantiles at f = 0", np.percentile(q, [10, 50, 90]).round(2), "share", o[0][1].round(2), "widths", o[0][2].round(2), flush=True)
b, h = o[0][1], o[0][2].astype(float); gi = U.gid(t)
for k in range(5): l = go(U.fake(t, 0., b, h, q, 900 + k), mq)[1]; print("  simulated f = 0: lnL", np.round(l - l[0], 1), flush=True)
sc = lambda x: np.hypot(x.vb, x.vp) / np.sqrt(q[gi] * F.G * t.M / t.a / 6); S = [U.fake(t, 0., b, h, q, 50 + k) for k in range(30)]
for lo, hi in ((0, .12), (.12, .25), (.25, .45), (.45, .8), (.8, 1.4)): k = t.R.between(lo, hi); d = lambda x: np.percentile(sc(x)[k], [16, 40, 60, 84]); y = np.array([d(x) for x in S]); print(f"R {lo}-{hi} n {k.sum()} speeds over model {np.round(d(t) / y.mean(0), 2)} +- {np.round(y.std(0) / y.mean(0), 2)}")
o, l = go(t, mq); P = U.parts(t, FG[[0, 5]]); st = np.r_[0, np.flatnonzero(np.diff(gi)) + 1]; kk = np.digitize(t.R, E.RB) - 1; L = []
for i, j in ((0, 0), (1, 5)): bb, hh = o[j][1], o[j][2]; W = P[i][:, :, 0] * (1 - bb[kk]) + (P[i][:, :, 1:] @ hh) * bb[kk]; C = np.add.reduceat(np.log(W), st, axis=1); m = C.max(0); L.append(m + np.log(np.exp(C - m).mean(0)))
g = L[1] - L[0]; c = t.groupby("ID").agg(M=("M", "first"), n=("R", "size"), dist=("dist", "first"), a=("a", "first"), age=("age", "first"), cen=("cen", "first")); c["gain"] = g; c["q"] = q; cl = pd.read_parquet(U.O + "clu.parquet").set_index("ID"); c["name"] = cl.name; c["off"] = cl.off; print("gain at 0.11 per cluster: sum", g.sum().round(1), "positive", (g > 0).sum(), "of", len(g)); print(c.sort_values("gain", ascending=False).head(12).round(2).to_string()); print(c[["M", "n", "dist", "a", "age", "off", "q", "gain"]].corr(method="spearman").gain.round(2).to_dict())
