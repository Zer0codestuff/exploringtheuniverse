"""Round 7: DR4 errors (never the values) of the three claimed M2 escapees."""
import sys, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import bulkrows as B, dcnss
ids = [6911870360985029632, 2685523104637923968, 2686021935024183552]
c = dcnss.cols(B.GS, "source_id ra dec pmra pmra_error pmdec pmdec_error parallax parallax_error parallax_pmra_corr parallax_pmdec_corr pmra_pmdec_corr phot_g_mean_mag bp_rp phot_bp_mean_mag phot_rp_mean_mag ruwe visibility_periods_used nu_eff_used_in_astrometry pseudocolour ecl_lat".split()); g = B.rows(B.GS, ids + [898707303799931392], c, 2)
c = dcnss.cols(B.GRV, "source_id radial_velocity radial_velocity_error rv_nb_transits grvs_mag rv_chisq_pvalue rv_renormalised_gof".split()); r = B.rows(B.GRV, ids, c, 2)
g.to_parquet("data/clusters/r7/claims_gs.parquet"); r.to_parquet("data/clusters/r7/claims_rv.parquet")
print(g[["source_id", "phot_g_mean_mag", "bp_rp", "parallax_error", "pmra_error", "pmdec_error", "ruwe", "visibility_periods_used"]].to_string()); print(r[["source_id", "radial_velocity_error", "rv_nb_transits", "grvs_mag"]].to_string())
