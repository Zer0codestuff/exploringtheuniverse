"""Matched table: one row per spectroscopic quasar and Gaia source, with separation, neighbours and DR4 AGN variability."""
import sys; sys.path.insert(0, "."); import pandas as pd, numpy as np, glob
from gdr4 import tap
D = "data/lensing/qso/"
def load():
    d = pd.read_parquet(D + "match.parquet"); m = pd.read_parquet(D + "mq.parquet"); d = d.join(m[["name", "ra", "dec", "type", "R", "z", "radio", "refn", "oflag"]], on="k", rsuffix="m")
    d["sep"] = np.hypot((d.ra - d.ram) * np.cos(np.radians(d.dec)), d.dec - d.decm) * 3600; d["ing"] = d.in_gaia_source.astype(str).str.lower() == "true"; d = d.drop_duplicates(["k", "source_id"])
    a = tap.tap_async("select source_id, fractional_variability_g, structure_function_index, non_qso_variability from gaiadr4.vari_agn", verbose=False).drop_duplicates("source_id"); d = d.merge(a, on="source_id", how="left")
    d["nall"] = d.groupby("k").source_id.transform("size"); d["ng"] = d.groupby("k").ing.transform("sum"); d["G"] = d.raw_g_mean_mag; return d
if __name__ == "__main__":
    d = load(); print(len(d), "rows", d.k.nunique(), "quasars; rows per quasar", d.nall.value_counts().head(5).to_dict(), "in gaia_source", d.ing.sum())
    p = d.sort_values("sep")[d.sort_values("sep").ing].drop_duplicates("k"); print("closest:", len(p), "alone in 2 arcsec", (p.ng == 1).sum(), "sep q", p.sep.quantile([.5, .9, .99]).round(2).tolist())
    x = p[(p.ng == 1) & (p.z > .8) & (p.sep < .8)].copy(); x["b"] = np.floor(x.G * 2) / 2
    print(x.groupby("b").agg(n=("ruwe", "size"), nru=("ruwe", "count"), med=("ruwe", "median"), p90=("ruwe", lambda v: v.quantile(.9)), p99=("ruwe", lambda v: v.quantile(.99)), p999=("ruwe", lambda v: v.quantile(.999)), n12=("ruwe", lambda v: (v > 1.2).sum()), n14=("ruwe", lambda v: (v > 1.4).sum()), n2=("ruwe", lambda v: (v > 2).sum()), en=("astrometric_excess_noise", "median"), fv=("fractional_variability_g", "median"), fv90=("fractional_variability_g", lambda v: v.quantile(.9)), nv=("fractional_variability_g", "count")).round(3).to_string())
