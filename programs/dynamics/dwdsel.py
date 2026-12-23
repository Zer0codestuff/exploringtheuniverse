"""Goal F sample: white dwarfs with parallax > 8 mas and G < 18 from DR4, including those without a parallax in gaia_source (parallax from the nss tables).
Single stars from the local pull of pull_wd5.py (all of gaia_source with parallax > 4.9 mas). -> data/dynamics/dwd/sample.parquet"""
import os, sys, glob, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
from gdr4 import tap; import ids; D = "data/dynamics/dwd/"; os.makedirs(D, exist_ok=True)
LO, HI, GM, OUT = dict(far=(5, 10, 16, "sample2"), mid=(1000 / 150, 10, 17.5, "sample3")).get(sys.argv[1]) if len(sys.argv) > 1 else (8, 1e4, 18, "sample")
def cut(d): return d[(d.parallax > LO) & (d.parallax <= HI) & (d.parallax / d.parallax_error > 10) & (d.g < GM) & (d.g + 5 * np.log10(d.parallax / 100) > 8.6 + 3.2 * d.bp_rp)]
if __name__ == "__main__":
    F = [pd.read_parquet(f).rename(columns=dict(phot_g_mean_mag="g")) for f in sorted(glob.glob("data/dynamics/hw/s5/*.parquet"))]; a = pd.concat([cut(f) for f in F]).drop_duplicates("source_id"); a["cat"] = "single"; print("gaia_source", len(a), flush=True); P = pd.concat([f[f.parallax > LO - 1] for f in F])[["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "g", "bp_rp", "ruwe"]].rename(columns=dict(parallax="plx_gs")); q = pd.read_parquet("data/dynamics/vol/accphot.parquet").rename(columns=dict(phot_g_mean_mag="g")); P = pd.concat([P, q[P.columns]]).drop_duplicates("source_id"); del F
    r = []
    for t, k in (("nss_two_body_orbit", "orbit"), ("nss_acceleration_astro", "acc")):
        x = tap.tap_async(f"select source_id, solution_type, parallax, parallax_error from gaiadr4.{t} where parallax > {min(LO, 5) if LO < 8 else 8}"); print(k, len(x), x.source_id.nunique(), flush=True)
        x = x.sort_values("parallax_error").drop_duplicates("source_id"); m = np.setdiff1d(x.source_id, P.source_id); print("  photometry missing", len(m), flush=True); q = [tap.tap(f"select source_id, ra, dec, pmra, pmdec, parallax as plx_gs, phot_g_mean_mag as g, bp_rp, ruwe from gaiadr4.gaia_source where source_id in ({','.join(map(str, m[i:i + 1500]))})") for i in range(0, len(m), 1500)]
        x = cut(x.merge(pd.concat([P[P.source_id.isin(x.source_id)]] + q).drop_duplicates("source_id"), on="source_id", how="left")); x["cat"] = k; print("  white dwarfs", len(x), x.solution_type.value_counts().to_dict(), "without gaia_source parallax", x.plx_gs.isna().sum(), flush=True); r.append(x)
    d = pd.concat(r + [a]).drop_duplicates("source_id"); d["MG"] = d.g + 5 * np.log10(d.parallax / 100); ids.chk(d).to_parquet(D + OUT + ".parquet"); print(len(d), d.cat.value_counts().to_dict())
    if LO < 8: sys.exit()
    k = d.parallax > 10
    for lo, hi in ((0, 15), (15, 16), (16, 17), (17, 17.5), (17.5, 18)): x = d[k & d.g.between(lo, hi)]; print(f"G {lo}-{hi}, 100 pc: {len(x)}", x.cat.value_counts().to_dict(), "ruwe null %.3f, > 1.4 %.3f" % (x.ruwe.isna().mean(), (x.ruwe > 1.4).mean()))
