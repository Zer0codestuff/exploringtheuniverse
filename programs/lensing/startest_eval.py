"""Look-elsewhere of the positive star signal of J0111+1713 from controls"""
import glob, pandas as pd, numpy as np; d = pd.concat([pd.read_csv(f) for f in glob.glob("data/lensing/qso/star/c*.csv")]).drop_duplicates(["tid", "k"]); V = np.arange(-600, 601, 25); T = 39628196005544736
B = d[[f"b{v}" for v in V]].values; S = B / d.sig.values[:, None]; print("controls", d[d.tid != T].tid.nunique()); me = d.tid == T; print(d[me][["r", "z", "k", "sig"]].to_string())
for k in "GK":
    i = np.flatnonzero(me & (d.k == k))[0]; print(k, "J0111 b:", dict(zip(V[::4], B[i][::4].round(2)))); j = B[i].argmax(); print("   max", V[j], B[i][j].round(2), S[i][j].round(2))
def stat(m, lo, hi):
    g = d.assign(sm=S[:, m].max(1), bm=B[:, m].max(1)).groupby("tid"); return pd.DataFrame(dict(s=g.sm.max(), b=g.bm.max(), sig=g.sig.min(), r=g.r.first()))
for lo, hi in ((-600, 600), (0, 600), (100, 600)):
    m = (V >= lo) & (V <= hi); a = stat(m, lo, hi); o = a.loc[T]; c = a.drop(T); q = c[c.sig.between(o.sig / 1.6, o.sig * 1.6)]
    for n, x in (("all", c), ("same noise", q)): print(lo, hi, n, len(x), f"J0111 max b/sigma {o.s:.2f} reached by {np.mean(x.s >= o.s):.3f}; max b {o.b:.2f} reached by {np.mean(x.b >= o.b):.3f}; controls 16,50,84,97.5%: b/sigma {np.percentile(x.s, [16, 50, 84, 97.5]).round(1)}, b {np.percentile(x.b, [16, 50, 84, 97.5]).round(2)}")
c = d[d.tid != T]; print("scatter of b/sigma at one velocity (robust)", 1.4826 * np.median(np.abs(S[~me.values] - np.median(S[~me.values], 0)), 0)[::8].round(2), "median b by velocity", np.median(B[~me.values], 0)[::8].round(2))
m = ~me.values & (d.sig < .3).values; print("b excluded: share of controls with b < value of a full star (1) at each velocity, i.e. b max < 1:", np.mean(B[m].max(1) < 1), "n", m.sum(), "largest b", np.percentile(B[m].max(1), [50, 90, 95, 99]).round(2))
