"""Why real spectroscopic binaries are measured less often than planted ones (dcreal.py): split by the light of the companion. dcreal2.py"""
import numpy as np, pandas as pd
D = "data/dynamics/vol/"; o = pd.read_parquet(D + "dcreal.parquet"); r = pd.read_parquet(D + "fgkfit.parquet").set_index("source_id"); o["jit"], o["red"], o["ef"] = [o.source_id.map(r[c]) for c in ("jit", "red", "e")]
def m2(K, P, e, M1, si=np.pi / 4):     # companion mass at the mean sin i
    x = K * si ** -1 * P ** (1 / 3) * np.sqrt(1 - e * e) / 29.785; q = np.linspace(.01, 5, 5000); return np.interp(x, q / (M1 + q) ** (2 / 3), q)
o["q"] = [m2(*z) / z[3] for z in zip(o.K1, o.P, o.e, o.M1)]; o = o[o.P.between(4, 30)]; print("P 4 to 30 yr;  q = companion mass / star mass for a mean tilt")
for lo, hi in ((0, .35), (.35, .6), (.6, 5)):
    k = o[o.q.between(lo, hi)]; u = k[k.sel]; e = k.pmeas; f = k.pok
    print(f"q {lo} to {hi}: {len(k)} stars | selected {k.sel.sum()} (pred {k.psel.sum():.1f}) | ok {k.okf.sum()} (pred {f.sum():.1f} +- {np.sqrt((f * (1 - f)).sum()):.1f}) | measured {k.meas.sum()} (pred {e.sum():.1f} +- {np.sqrt((e * (1 - e)).sum()):.1f}) | lost by jitter > 0.5 mas {(u.jit >= .5).sum()}, red > 2 {(u.red >= 2).sum()}, e > 0.93 {(u.ef >= .93).sum()}")
m = pd.read_parquet(D + "dcmock.parquet"); m = m[m.sel == True]; print("planted, share with jitter > 0.5 mas:", m.groupby("kind").jit.apply(lambda x: round((x >= .5).mean(), 3)).to_dict())
f = pd.read_parquet(D + "final.parquet"); f = f[f.P.between(3, 30)]; f["dkbin"] = pd.cut(f.dGK, [-.5, -.05, .05, .1, .2, .4, 1.]); print("real stars of the census by K excess (light of the companion):"); print(f.groupby("dkbin", observed=True).agg(n=("ok", "size"), jit5=("jit", lambda x: round((x >= .5).mean(), 3)), red2=("red", lambda x: round((x >= 2).mean(), 3)), meas=("meas", "mean")).round(3))
print("faint companions (q < 0.6) by period, measured / predicted:")
for lo, hi in ((4, 7), (7, 10), (10, 30), (7, 30), (4, 10)): k = o[(o.q < .6) & o.P.between(lo, hi)]; e = k.pmeas; print(f"   {lo} to {hi} yr: {k.meas.sum()} of {len(k)}, predicted {e.sum():.1f} +- {np.sqrt((e * (1 - e)).sum()):.1f}")
