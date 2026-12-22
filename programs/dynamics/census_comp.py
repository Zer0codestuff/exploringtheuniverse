"""Fraction of nearby bright stars with a usable DR4 velocity: the correction for the encounter rate."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B
from concurrent.futures import ProcessPoolExecutor
if __name__ == "__main__":
    x = B.index(B.GS); f = x.file.sample(150, random_state=4); c = ["source_id", "parallax", "parallax_error", "external_apparent_grvs", "grvs_mag", "phot_g_mean_mag", "bp_rp", "radial_velocity", "rv_expected_sig_to_noise", "astrometric_params"]
    with ProcessPoolExecutor(2) as ex: d = pd.concat([r for r in ex.map(B._go, [(B.GS, a, "phot_g_mean_mag < 15.5 and (parallax > 4 or parallax is null)", c) for a in f]) if r is not None])
    d.to_parquet("data/dynamics/census_comp.parquet"); d["g"] = d.external_apparent_grvs.fillna(d.phot_g_mean_mag - .35 - .35 * d.bp_rp.fillna(1.5)); u = d.radial_velocity.notna() & (d.rv_expected_sig_to_noise.fillna(99) > 5) & (d.parallax / d.parallax_error > 10); print(len(x), "files, sampled", len(f), len(d))
    print(d.assign(u=u, nopar=d.parallax.isna()).groupby(pd.cut(d.g, [2, 8, 10, 11, 12, 13, 13.5, 14]))[["u", "nopar"]].agg(["mean", "size"]).round(3))
