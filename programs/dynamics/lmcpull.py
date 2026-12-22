"""Blue stars (bp_rp < 0.1, 12 < G < 20) without significant parallax within 30 deg of the LMC and of the mirror point (b -> -b, which keeps the solar reflex motion), by HEALPix level 3. Usage: lmcpull.py lmc|mir"""
import sys, os, time, numpy as np; sys.path[:0] = ["."]
from gdr4.tap import tap_async
import healpy as hp, astropy.units as u; from astropy.coordinates import SkyCoord
L = SkyCoord(81.28, -69.78, unit="deg"); g = L.galactic; name = sys.argv[1]
c = L if name == "lmc" else SkyCoord(l=g.l, b=-g.b, frame="galactic").icrs
px = hp.query_disc(8, hp.ang2vec(c.ra.deg, c.dec.deg, lonlat=True), np.radians(30), nest=True); print(name, c.ra.deg, c.dec.deg, len(px), flush=True)
cut = "(pmra-1.91)*(pmra-1.91)+(pmdec-0.23)*(pmdec-0.23) > 0.25" if name == "lmc" else "pmra > -1000"
S = 2**35 * 4**9
for r in range(4):
    for p in px:
        f = f"data/dynamics/lmc/{name}_{p:03d}.parquet"
        if os.path.exists(f): continue
        try:
            d = tap_async(f"""select source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr, phot_g_mean_mag, bp_rp, phot_bp_mean_flux_over_error, phot_rp_mean_flux_over_error, phot_bp_mean_flux, phot_rp_mean_flux, phot_g_mean_flux, teff, logg, ebpminrp, classprob_dsc_combmod_quasar, ruwe, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, radial_velocity, radial_velocity_error, astrometric_params, astrometric_excess_noise, visibility_periods_used
              from gaiadr4.gaia_source where source_id >= {p*S} and source_id < {(p+1)*S} and bp_rp < 0.1 and phot_g_mean_mag < 20 and phot_g_mean_mag > 12 and pmra_error < 0.4 and parallax < 4*parallax_error + 0.02
              and {cut}""", cache=False, poll=4, maxwait=900, verbose=False)
            d.to_parquet(f); print(p, len(d), flush=True)
        except Exception as e: print(p, "fail", repr(e)[-80:], flush=True); time.sleep(10)
