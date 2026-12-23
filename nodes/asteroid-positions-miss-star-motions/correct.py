"""Correction of asteroid positions whose reference stars were kept at their catalogue places.
    from correct import correction
    dra_cosdec, ddec = correction("T05", "V", 2025.3, ra_deg, dec_deg)      # arcsec, to be ADDED to the reported position
The rule: true position = reported position + mu * (t - T0), with mu the mean motion of the reference stars at that place (star_motions.csv: Gaia DR3, G 15 to 17, HEALPix level 4 nested, mas per year) and T0 the epoch of the catalogue.
`share` is the part of the star motion that is missing. It was measured between 0.88 and 1.01 for ATLAS (it depends on the stars assumed); the default 0.95 is the middle, with an error of about 0.1.
The labels are those of the 80-column format of the Minor Planet Center (V Gaia DR2, U Gaia DR1, q UCAC4, u UCAC3). Positions with label U must not be corrected twice: use this rule OR the table of Eggl et al. 2020."""
import os
import numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
RULES = [(("T05", "T08", "M22", "W68", "R17"), "V", 2015.5, 2018.4, 2100.), (("P07",), "V", 2000., 2000., 2100.), (("G96", "703"), "q", 2000., 2000., 2100.), (("D29",), "q", 2000., 2000., 2021.),
         (("I41", "T05", "T08", "G96", "703"), "U", 2015., 2015., 2100.)]
_m = np.genfromtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), "star_motions.csv"), delimiter=",", names=True)
def correction(station, label, year, ra, dec, share=.95):
    for s, l, t0, a, b in RULES:
        if station in s and label == l and a <= year < b:
            i = HEALPix(16, "nested").lonlat_to_healpix(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg); return share * _m["pmra_cosdec"][i] * (year - t0) / 1e3, share * _m["pmdec"][i] * (year - t0) / 1e3
    return 0 * np.asarray(ra, float), 0 * np.asarray(ra, float)
if __name__ == "__main__": print("ATLAS T05, 2026.0, RA 0, Dec 0: add %.3f, %.3f arcsec" % correction("T05", "V", 2026., 0., 0.)); print("ATLAS T05, 2026.0, RA 180, Dec 0: add %.3f, %.3f arcsec" % correction("T05", "V", 2026., 180., 0.))
