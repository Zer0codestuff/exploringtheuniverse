"""100 pc dark-companion census: detections, selection function, rates."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
from tiorb import m2dark
D = "data/dynamics/vol/"; A12 = lambda m2, m1: m2 / (m1 + m2) ** (2 / 3)
m = pd.read_parquet(D + "dcmock.parquet"); m = m[m.err.isna()] if "err" in m else m; f = pd.read_parquet(D + "fgkfit.parquet"); NF = 57243
def base(d): return (d.n >= 25) & (d.jit < .5) & (d.e < .93) & (d.red < 2)
f["ok"], m["ok"] = base(f), base(m)
f["AK"] = A12(1.2, f.M1); m["AK"] = A12(1.2, m.M1)
for d in (f, m): d["bh"] = d.ok & (d.Amin > 1); d["ns"] = d.ok & (d.A > d.AK) & (d.Amin > .8 * d.AK) & (d.A < 1.1); d["meas"] = d.ok & (d.Amin / d.A > .8) & (d.A < 1.1)
PB = [2.5, 5, 10, 20, 40, 100]
if __name__ == "__main__":
    print(len(m), "injections; real: bh", f.bh.sum(), "ns", f.ns.sum(), "measured", f.meas.sum()); print("in 5-parameter sample, by period:"); print(m.groupby(["kind", pd.cut(m.P0, PB)], observed=True).agg(n=("in_sample", "size"), sample=("in_sample", "mean"), sel=("sel", "mean"), ok=("ok", "mean"), bh=("bh", "mean"), ns=("ns", "mean"), meas=("meas", "mean")).round(3).to_string())
    b = m[(m.kind == "bh")]; e = b.groupby(pd.cut(b.P0, PB), observed=True).bh.mean(); print("BH limits 95% per bin (3/N/eff):", {str(k): "%.1e" % (3 / NF / v) for k, v in e.items()}, "| all 5-100 yr, log-uniform: %.1e" % (3 / NF / b[b.P0 > 5].bh.mean()), "| 2.5-100: %.1e" % (3 / NF / b.bh.mean()))
    print(f[f.ns].sort_values("A", ascending=False)[["source_id", "G", "M1", "plxo", "P", "e", "A", "Amin", "m2", "m2lo", "jit", "red", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "acc", "onseq"]].round(2).to_string())
