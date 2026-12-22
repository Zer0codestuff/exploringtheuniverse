"""Rates of dark companions per FGK dwarf within 100 pc, corrected with the injections."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dcfinal as F
from scipy.stats import chi2
d = pd.read_parquet(F.D + "final.parquet"); m = F.mocks(); E = F.Eff(m); R = F.msgrid(); N = F.NF + (d.src != "main").sum()
def pois(k, c=.95): return (chi2.ppf((1 - c) / 2, 2 * k) / 2 if k else 0., chi2.ppf((1 + c) / 2, 2 * k + 2) / 2)
q = d[d.meas & d.P.between(3, 30) & d.A.between(.28, 1.1)].copy(); q["w"] = .5; b = np.array([.28, .33, .38, .43, .48, .55, .65, 1.1]); q["b"] = pd.cut(q.A, b)
for it in range(25):
    q["pd"] = F.pdark(q, R, .5)[0] if it == 0 else q.pd; p0 = q.pd.clip(1e-6, 1 - 1e-6) if it == 0 else p0; o = p0 / (1 - p0); q["pp"] = o * q.w / (1 - q.w) / (1 + o * q.w / (1 - q.w)); q["w"] = q.groupby("b", observed=True).pp.transform("mean").clip(.01, .99)
q["eff"] = E(q.P, q.e, q.m2.clip(.45, 2.5)); q.drop(columns="b").to_parquet(F.D + "rate.parquet")
if __name__ == "__main__":
    print("parents", N); print(q.groupby("b", observed=True).agg(n=("A", "size"), dark=("pp", "sum"), frac=("w", "mean"), m2=("m2", "median"), e=("e", "median")).round(2).to_string()); g = np.random.default_rng(0)
    def rate(s, lo, hi, P1, P2):
        z = s[s.m2.between(lo, hi) & s.P.between(P1, P2)]; w = (z.pp / z.eff).values; B = [w[g.integers(len(w), size=g.poisson(len(w)))].sum() for _ in range(1000)] if len(w) else [0]; return z.pp.sum(), w.sum() / N, np.std(B) / N
    for lo, hi in ((.5, .6), (.6, .7), (.7, .85), (.85, 1.05), (1.05, 1.2), (1.2, 2.5), (.5, .85), (.85, 2.5)): print(f"M2 {lo}-{hi}:", " | ".join("P %g-%g: n %.1f rate/dex %.1e +- %.1e" % (a, c, *(lambda r: (r[0], r[1] / np.log10(c / a), r[2] / np.log10(c / a)))(rate(q, lo, hi, a, c))) for a, c in ((3, 5), (5, 10), (10, 20), (3, 20))))
    z = q[q.m2.between(1.15, 2.5)]; print(z[["source_id", "P", "e", "m2", "pp", "eff"]]); 
    # neutron star mass range at 5 to 100 yr: detected by the frozen rule plus HD 15249 (found on its curvature)
    n = m[(m.kind == "ns") & m.M2.between(1.3, 2.2)]; n = n.assign(det=n.ok & (n.A > .7) & (n.Amin > .6)); bns = d[d.ok & (d.A > .7) & (d.Amin > .6)]; print("A > 0.7 and A_min > 0.6:", bns[["source_id", "P", "e", "A", "Amin", "m2", "dGK", "pd"]].round(3).to_string()); cont = m[m.kind.isin(["ms", "tr", "wd"])]; cont = cont.assign(det=cont.ok & (cont.A > .7) & (cont.Amin > .6)); print("injected others passing:", cont.groupby("kind").det.mean().to_dict())
    for a, c in ((5, 10), (10, 20), (20, 50), (50, 100), (5, 50)): u = n[n.P0.between(a, c)]; print(f"NS P {a}-{c}: efficiency {u.det.mean():.3f}, 95% limit for zero {3/N/u.det.mean():.1e}")
    u = n[n.P0.between(5, 50)].det.mean(); print("rate for k detected, 5 to 50 yr:", {k: ["%.1e" % (x / N / u) for x in (k, *pois(k))] for k in (1, 2, 3)})
    B = m[m.kind == "bh"]; print("BH:", {(a, c): "eff %.2f limit %.1e" % (B[B.P0.between(a, c)].bh.mean(), 3 / N / B[B.P0.between(a, c)].bh.mean()) for a, c in ((5, 10), (10, 20), (20, 40), (40, 100), (5, 50), (5, 100))})
