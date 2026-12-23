"""Round 7: forecast for the claimed star thrown out of M15 (J0731+3717). Prints ERRORS and quality only, never the DR4 values."""
import sys, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import bulkrows as B, dcnss
ids = [898707303799931392]
c = dcnss.cols(B.GS, "source_id pmra_error pmdec_error parallax parallax_error phot_g_mean_mag ruwe visibility_periods_used astrometric_params_solved".split()); g = B.rows(B.GS, ids, c, 1)
c = dcnss.cols(B.GRV, "source_id radial_velocity radial_velocity_error rv_nb_transits grvs_mag".split())
try: r = B.rows(B.GRV, ids, c, 1)
except ValueError: r = pd.DataFrame(columns=c)
g.to_parquet("data/clusters/r7/j0731_gs.parquet"); r.to_parquet("data/clusters/r7/j0731_rv.parquet")
print(g.drop(columns=["parallax"]).T); print("has rv", len(r), r[[x for x in r.columns if x not in ("radial_velocity",)]].T)
