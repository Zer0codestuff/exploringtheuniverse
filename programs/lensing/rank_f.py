"""Faint channel: joint fits of the fetched light-curve events. Real lens for bumps, mirror lens for dips."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cuts_a as q, faint, pandas as pd, numpy as np
pd.set_option("display.width", 260)
d = pd.read_parquet(q.R + "/data/lensing/faint_joint.parquet").merge(faint.queue()[["source_id", "kind", "g", "kb", "eb", "kr", "er"]], on="source_id"); D = pd.read_parquet(q.R + "/data/allsky/cat/VariMicrolensing.parquet"); d["dpac"] = d.source_id.isin(D.source_id)
for s, nm, k in (("p", "BUMPS", 1), ("m", "DIPS", -1)):
    x = d[d.kind == k]; f = q.feats(x, s); f["tier"] = q.tier1(f); f["d5"] = x.s_c5 - x[s + "_ca"]; f["c5"] = x.s_c5 / (x.s_nt - 5)
    y = f.drop(columns=["best", "rms", "nev"]).join(x[["source_id", "g", "dpac", f"{s}_t0", f"{s}_thE", f"{s}_piE", f"{s}_plx", f"{s}_k", f"{s}_rms", f"{s}_noise", "ck", "ke", "kP", "s_nt", "kb", "eb", "kr", "er"]]).sort_values("d5", ascending=False)
    print(nm, len(x), "tier1", f.tier.sum(), "d5>30", (f.d5 > 30).sum()); print(y.head(int(sys.argv[1]) if len(sys.argv) > 1 else 25).round(3).to_string(index=False))
