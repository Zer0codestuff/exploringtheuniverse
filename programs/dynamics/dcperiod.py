"""Is the drop of white dwarf companions beyond 10 yr real? Control: ordinary stellar companions through the same selection, forward-modelled counts in observed (A, P) cells."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dcfinal as F
from scipy.stats import norm
d = pd.read_parquet(F.D + "final.parquet"); q = pd.read_parquet(F.D + "rate.parquet"); m = F.mocks(); N = 57413; PB = [2.5, 3.5, 5, 7, 10, 14, 20, 40]
z = d[d.meas]; w = q[q.m2.between(.5, .85)]; ms = m[m.kind.isin(["ms"])]; wd = m[(m.kind == "wd") & m.M2.between(.5, .85)]
o = pd.DataFrame({"MS-like seen (0.1<A<0.28)": np.histogram(z.P[z.A.between(.1, .28)], PB)[0], "WD seen": np.histogram(w.P, PB, weights=w.pp)[0].round(1)}, index=[f"{a}-{b}" for a, b in zip(PB, PB[1:])])
# expected shape for a flat dN/dlogP over 2.5 to 100 yr, in OBSERVED period (scatter of the fit included)
f = lambda s: np.histogram(s.P, PB)[0] / len(s); lm = ms[ms.meas & ms.A.between(.1, .28)]; lw = wd[wd.meas]; o["flat MS eff"] = np.histogram(lm.P, PB)[0] / len(ms); o["flat WD eff"] = np.histogram(lw.P, PB)[0] / len(wd); o["MS rate (arb)"] = o.iloc[:, 0] / o["flat MS eff"] / N; o["WD rate per 1.6 dex"] = o.iloc[:, 1] / o["flat WD eff"] / N; o["ratio WD/MS"] = o["WD rate per 1.6 dex"] / o["MS rate (arb)"]; print(o.round(5).to_string())
print("WD e by period:", w[w.pp > .8].groupby(pd.cut(w.P, [3, 5, 7, 10, 20])).e.describe().round(2).to_string())
# mass-blind check: all measured with A 0.38 to 0.55 whatever the K excess
print(np.histogram(z.P[z.A.between(.38, .55)], PB)[0], (np.histogram(lw.P[lw.A.between(.38, .55)], PB)[0] / len(wd)).round(3)); x = z[z.A.between(.36, .6) & z.P.between(9, 25)]; print(x[["source_id", "P", "e", "A", "Amin", "M1", "m2", "dGK", "dm2", "fluxratio", "pd"]].round(3).sort_values("P").to_string())
