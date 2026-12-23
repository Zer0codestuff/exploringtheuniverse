"""Round 6: opened scan and fixed splits. ocbhopen.py"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfit as E, ocbhrun as U
s = U.load(); FG = E.FG
def show(n, t):
    t = t[t.groupby("ID").ID.transform("size") > 25].sort_values("ID", kind="stable").reset_index(drop=True); o = U.fit(t); l = U.ln(o); f, g, up = E.best(l); print(f"{n:34s} clusters {t.ID.nunique():4d} stars {len(t):6d} f {f:.4f} gain {g:.1f} upper {up:.3f} | lnL {np.round(l - l.max(), 1)}", flush=True); return o
o = show("ALL", s); q = np.array([np.exp(np.log(E.MQ) @ x[3]) for x in o]); L = np.array([x[1] for x in o]); print("binary share by radius at f = 0 and best", L[0].round(2), L[U.ln(o).argmax()].round(2)); np.savez(U.O + "open.npz", l=U.ln(o), q=q)
c = s.groupby("ID").agg(dist=("dist", "first"), age=("age", "first"), M=("M", "first"), n=("R", "size"), a=("a", "first"))
for k in c.columns: md = c[k].median(); show(f"{k} below {md:.4g}", s[s.ID.map(c[k]) <= md]); show(f"{k} above", s[s.ID.map(c[k]) > md])
ms = s[(s.cls != "giant")]; d = ms.groupby("ID", group_keys=False).apply(lambda t: pd.Series(t.MG - np.interp(t.nueff, *(lambda b: (b.index.map(lambda i: i.mid).astype(float), b.values))(t.groupby(pd.cut(t.nueff, 12), observed=True).MG.median())), index=t.index)); ok = s.index.isin(d.index[d > -.25]); show("photometric singles", s[ok])
for n, k in (("bright half, G < 14", s.g < 14), ("faint half", s.g >= 14)): show(n, s[k])
