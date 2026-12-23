"""Transmitter power that the search would have seen, for a random sample of stars with a combined RVS spectrum.
RVS zero point 21.318467 mag = 1 e-/s (all bins). Noise per bin and CCD: star + 70 (stray light) + 9 (read-out)^2 electrons (Sartoretti et al. 2026)."""
import sys, numpy as np, pandas as pd, rvsio as R
sys.path.insert(0, R.ROOT)
from gdr4 import tap
ZP = 21.318467; FV = 9.6e-10 * 240 / (6.62607e-27 * 2.99792e10 / 8.58e-5)   # photons/cm2/s of a G_RVS = 0 star over 24 nm
AEFF = 10 ** (.4 * ZP) / FV                                                   # effective collecting area [cm2]
LAM, D10 = 858e-9, np.pi * 25.
def flux_limit(grvs, nccd, s0=12.):
    """Line energy flux [W/m2] that gives an expected S of s0 (12: 90 percent completeness)."""
    e = 10 ** (-.4 * (grvs - ZP)) * 4.4 / 961; sig = np.sqrt(e + 79.)
    ne = s0 * sig / np.sqrt(nccd) * 3.19 / np.sqrt(2.26) / .95               # electrons in one CCD exposure of 4.4 s
    return ne / 4.4 / AEFF * 2.315e-12 * 1e-3                                # erg/cm2/s -> W/m2
def power(F, dpc):
    return F * (LAM * dpc * 3.0857e16) ** 2 / D10                             # diffraction limited 10 m aperture aimed at us
if __name__ == "__main__":
    print("A_eff [m2]", AEFF / 1e4, "limit at G_RVS 14, 60 CCD:", flux_limit(14., 60), "W/m2; at 100 pc", power(flux_limit(14., 60), 100) / 1e3, "kW")
    q = tap.tap_async("select a.source_id, a.external_apparent_grvs, a.rvs_spec_sig_to_noise, a.rv_nb_transits, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp from gaiadr4.gaia_source g join gaiadr4.all_source_rvs a using (source_id) where g.random_index between 1000000 and 9000000 and a.rvs_spec_sig_to_noise is not null")
    print(len(q)); q.to_parquet(R.D + "sample.parquet"); print(q.describe().to_string())
