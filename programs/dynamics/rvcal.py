"""How often is a DR4 velocity simply wrong? Two-component fit (local velocity distribution plus a flat floor on +-1000 km/s) to an unselected sample of 24 strips of nearby stars.
Usage: rvcal.py pull K | rvcal.py fit   -> data/dynamics/census/rvcal.csv"""
import os, sys, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))); D = "data/dynamics/rvcal/"; os.makedirs(D, exist_ok=True)
if sys.argv[1] == "pull":
    from gdr4.tap import tap_async
    k = int(sys.argv[2]); T = 12 * 4**12 * 2**35; R = [((k + j / 1) / 24 + .013) for j in range(1)]; a = int((k + .37) / 24 * 12 * 4**12) * 2**35; b = a + int(12 * 4**12 / 2500) * 2**35
    d = tap_async(f"select source_id,l,b,parallax,pmra,pmdec,ra,dec,radial_velocity,radial_velocity_error,rv_nb_transits,rv_expected_sig_to_noise,grvs_mag,phot_g_mean_mag,rv_single_outlier_probability from gaiadr4.gaia_source where source_id>={a} and source_id<{b} and radial_velocity is not null and parallax>1 and parallax_over_error>10", poll=3, maxwait=900); print(k, len(d)); assert len(d) < 50000; d.to_parquet(f"{D}{k:02d}.parquet")
