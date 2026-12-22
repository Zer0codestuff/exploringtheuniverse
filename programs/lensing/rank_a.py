"""Apply the frozen channel A cuts: real-lens candidates and mirror-lens false alarms."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cuts_a as q, pandas as pd, numpy as np
pd.set_option("display.width", 250)
d, n = q.load(); print(n, "files", len(d), "joint fits")
for s, nm in (("p", "REAL"), ("m", "MIRROR")):
    f = q.feats(d, s); k = q.tier1(f); print(nm, k.sum(), 'base', q.passed(f).sum(), " loose:", q.passed(f, {**q.C, "dast": -40, "rphot": 4, "rast": 3, "ksig": 5, "nev": 2}).sum())
    x = f[k].drop(columns=["best"]).join(d.loc[k, ["source_id", "g", f"{s}_t0", f"{s}_thE", f"{s}_piE", f"{s}_plx", f"{s}_k", f"{s}_rms", f"{s}_noise", "ck", "ke", "kP", "s_nt"]]).sort_values("margin", ascending=False)
    if len(x): print(x.head(40).round(3).to_string(index=False)); x.to_csv(q.R + f"/data/lensing/chan_a_{nm.lower()}.csv", index=False)
