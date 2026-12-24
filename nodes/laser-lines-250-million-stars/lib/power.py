"""Transmitter power that the search would have seen (10 m mirror pointed at us)."""
import numpy as np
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
