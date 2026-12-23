"""Round 5 goal 1: DR4 orbits, velocities and neighbours of the Hyades sample from the bulk files."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import bulkrows as B, dcnss
from hyget import D; a = pd.read_parquet(D + "hyacc.parquet"); ids = a.source_id.values
P = "Non-single_stars/NssTwoBodyOrbit/"; c = dcnss.cols(P, "source_id solution_type period eccentricity semi_major_axis inclination parallax semi_amplitude_primary significance".split()); n = B.rows(P, ids, c, 3); n.to_parquet(D + "hynss.parquet"); print("orbits", len(n), n.source_id.nunique(), flush=True)
c = dcnss.cols(B.GRV, "source_id ra dec radial_velocity radial_velocity_error rv_nb_transits rv_amplitude_robust rv_renormalised_gof vbroad phot_g_mean_mag bp_rp".split()); r = B.rows(B.GRV, ids, c, 3); r.to_parquet(D + "hyrv.parquet"); print("rv", len(r), list(r.columns), flush=True)
c = dcnss.cols(B.GS, "source_id ra dec phot_g_mean_mag bp_rp ruwe ipd_frac_multi_peak ipd_gof_harmonic_amplitude".split()); g = B.rows(B.GS, ids, c, 3); g.to_parquet(D + "hygs.parquet"); print("DONE", len(g), flush=True)
