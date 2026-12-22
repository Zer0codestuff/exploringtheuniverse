"""Audit encounter candidates with raw epochs: 5p versus 7p astrometry and epoch radial velocities. Usage: enc_epochs.py K N (one slice)."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
from gdr4 import epochs, fit
K, N = int(sys.argv[1]), int(sys.argv[2]); s = pd.read_parquet("data/dynamics/enc_mc.parquet")
s = s[(s.d50 < 1.2) & (s.ruwe.fillna(1) < 4) & (s.radial_velocity.abs() < 450)].sort_values("source_id").iloc[K::N]; ids = s.source_id.tolist(); out = []
epochs.fetch(ids); R = epochs.fetch(ids, "EPOCH_PARAMETERS_RVS_SINGLE")
for i in ids:
    o = dict(source_id=i)
    try:
        b = epochs.load(i); a, z = fit.linear(b, 1), fit.linear(b, 2); o.update(n=len(b), jit5=a["jitter"], jit7=z["jitter"], dlnL=z["lnL"] - a["lnL"], ax=z["p"]["accra"], exa=z["err"]["accra"], ay=z["p"]["accdec"], eya=z["err"]["accdec"], pmra7=z["p"]["pmra"], pmdec7=z["p"]["pmdec"])
    except Exception as e: o["err"] = repr(e)[:80]
    r = R[i]; o["nrv"] = len(r); out.append(o)
    if len(r) and K == 0 and not globals().get("shown"): shown = 1; print(list(r.columns), flush=True)
pd.DataFrame(out).to_parquet(f"data/dynamics/enc_ep_{K}.parquet"); print("slice", K, len(out), flush=True)
