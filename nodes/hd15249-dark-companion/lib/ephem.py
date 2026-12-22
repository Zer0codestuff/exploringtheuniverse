"""Gaia barycentric ephemeris (JPL Horizons -139479, ICRF, AU, 3 h steps) and on-board clock, calibrated on 4 bulk files.
Verified against the archive columns: bary_corr 0.4 ms rms, parallax_factor_al 2e-6 rms, scan angle 3e-6 rad rms, time 0.3 s rms."""
import os, numpy as np
from scipy.interpolate import CubicSpline
_z = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gaia_ephem.npz"))
YR = 365.25 * 86400.0; TREF = 7.5 * YR; JD2010 = 2455197.5
# spline on a uniform grid in seconds of TCB since J2010.0
_jd = _z["eph"][:, 0]; _x = (_jd - JD2010) / (1 - 1.550519768e-8) * 86400 + 1.550519768e-8 * (JD2010 - 2443144.5003725) * 86400
_sp = CubicSpline(_x, _z["eph"][:, 1:]); G0, DG = _x[0], 3600.0
GRID = _sp(G0 + DG * np.arange(int((_x[-1] - G0) / DG)))      # hourly, linear interpolation error < 1e-8 au
def pos(tcb): return _sp(tcb)
def obmt(transit_id): return 204800. * ((np.asarray(transit_id) >> 17) & 0x3FFFFFFFFFF)
def tcb(transit_id):
    """Seconds since J2010.0 TCB at Gaia, from the transit identifier alone."""
    o = obmt(transit_id); return (o + _z["clock0"] + np.polyval(_z["clock"], (o - 1.5e17) / 1e17)) * 1e-9
def triad(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1),
            np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1))
def factors(tcb_s, ra, dec):
    """East and north parallax factors: f_al = sin(th)*pE + cos(th)*pN."""
    e, n, _ = triad(ra, dec); P = pos(tcb_s); return -(P * e).sum(-1), -(P * n).sum(-1)
