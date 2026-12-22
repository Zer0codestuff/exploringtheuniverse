"""Rank oscan.parquet and calibrate with the whole-year-shift null. s = min(dL_v, dL_n) if theta_E < 15 mas and theta_E > 3 errors in both, else 0."""
import os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); pd.set_option("display.width", 270); pd.set_option("display.max_columns", 50)
def sc(d): ok = (d.v_thE < 15) & (d.n_thE < 15) & (d.v_thE > 3 * d.v_ethE) & (d.n_thE > 3 * d.n_ethE) & (d.v_ethE < 2) & (d.sv < .5); return np.where(ok, np.minimum(d.dL_v, d.dL_n), 0)
if __name__ == "__main__":
    X = "_pub" if os.environ.get("PUB") == "1" else ""
    d = pd.read_parquet(R + f"/data/ogle/oscan{X}.parquet"); n = pd.read_parquet(R + f"/data/ogle/oscan{X}_null.parquet"); d["s"] = sc(d); n["s"] = sc(n); d["own"] = d.ev.map(n.assign(m=np.where(n.v_thE > 0, np.minimum(n.dL_v, n.dL_n), 0)).groupby("ev").m.max()); V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet", columns=["source_id"]); d["dpac"] = d.source_id.isin(V.source_id); d = d[(d.v_t0 > -2.9) & (d.v_t0 < 2.5)]
    for c in (6, 9, 12, 16, 20, 25, 30, 40): print(c, "real %d of %d (%.4f)" % ((d.s > c).sum(), len(d), (d.s > c).mean()), "null %d of %d (%.4f)" % ((n.s > c).sum(), len(n), (n.s > c).mean()))
    print(d[d.s > 5].sort_values("s", ascending=False)["ev source_id dpac nk peak s own dL_v dL_n gv sv v_t0 v_tE v_u0 v_piE v_epiE v_thE v_ethE n_thE v_plx v_M n_M v_gs v_fs".split()].head(45).round(2).to_string())
