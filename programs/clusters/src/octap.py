"""Round 11: (a) DR4 parallaxes of stars with a speed but no parallax in gaia_source (double stars), (b) stars without a speed, nearer than 400 pc, G < 16.5"""
import sys, time; sys.path.insert(0, "."); from gdr4 import tap
w = sys.argv[1]; t = time.time()
if w == "a": q = "select s.source_id, a.parallax, a.parallax_error, a.pmra, a.pmra_error, a.pmdec, a.pmdec_error, a.ruwe from gaiadr4.gaia_source s join gaiadr4.all_source_astrometry a on a.source_id = s.source_id where s.parallax is null and s.radial_velocity is not null and a.parallax > 2"
else: q = "select source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, grvs_mag from gaiadr4.gaia_source where parallax > 2.5 and phot_g_mean_mag < 16.5 and radial_velocity is null"
d = tap.tap_async(q); print(w, len(d), int(time.time() - t), flush=True); d.to_parquet("data/clusters/r12/tap_%s.parquet" % w)
