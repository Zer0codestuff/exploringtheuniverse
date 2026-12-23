"""Round 5 goal 2: all AstroSpectroSB1 orbits of DR4 from the bulk files -> data/clusters/r5/assb1.parquet"""
import sys; sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B, dcnss
c = "source_id ra dec solution_type parallax parallax_error pmra pmdec period period_error t_periastron eccentricity eccentricity_error inclination inclination_error arg_periastron arg_periastron_error semi_major_axis semi_major_axis_error semi_amplitude_primary semi_amplitude_primary_error significance gof correlations bit_index flags astrometric_jitter astrometric_n_good_obs_al rv_n_good_obs_primary center_of_mass_velocity tuwe a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes conf_spectro_period g_luminosity_ratio".split()
P = "Non-single_stars/NssTwoBodyOrbit/"; d = B.scan(P, "solution_type = 'AstroSpectroSB1'", dcnss.cols(P, c), 3); d.to_parquet("data/clusters/r5/assb1.parquet"); print("DONE", len(d))
