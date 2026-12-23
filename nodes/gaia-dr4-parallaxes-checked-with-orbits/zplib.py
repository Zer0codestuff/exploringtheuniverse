"""Parallax zero point from orbits: orbit size on the sky (mas) over orbit size from velocities (AU) is a parallax."""
import numpy as np
def prep(d):
    d = d.copy(); P = d.period / 365.25; i = np.radians(d.inclination); a1 = d.semi_amplitude_primary * P * np.sqrt(1 - d.eccentricity ** 2) / (29.7847 * np.sin(i)); d["orbit_parallax"] = d.semi_major_axis / a1; d["r"] = np.log(d.orbit_parallax / d.parallax)
    d["rel"] = np.sqrt((d.semi_major_axis_error / d.semi_major_axis) ** 2 + (d.semi_amplitude_primary_error / d.semi_amplitude_primary) ** 2 + (np.radians(d.inclination_error) / np.tan(i)) ** 2 + (d.eccentricity * d.eccentricity_error / (1 - d.eccentricity ** 2)) ** 2); return d
def solve(d, corr=False, clip=3., tau=.012):
    """ln(orbit parallax / Gaia parallax) = ln s + ln(1 - Z/parallax) - c * companion_light. Returns ln s, Z (mas), c"""
    pl = (d.parallax - (d.tentative_parallax_bias if corr else 0.)).values; y = d.r.values + np.log(d.parallax.values / pl); w = 1 / np.sqrt(d.rel.values ** 2 + tau ** 2); k = np.ones(len(d), bool); Z = 0.
    for _ in range(40):
        q = np.clip(1 - Z / pl, .3, None); X = np.c_[np.ones(len(d)), -1 / (pl * q), -d.companion_light.values]; y1 = y - np.log(q) - Z / (pl * q); c = np.linalg.lstsq(X[k] * w[k, None], y1[k] * w[k], rcond=None)[0]; k2 = np.abs((y1 - X @ c) * w) < clip
        if (k2 == k).all() and abs(c[1] - Z) < 1e-6: break
        k, Z = k2, c[1]
    return c
def boot(d, corr=False, n=40): g = np.random.default_rng(3); return np.std([solve(d.iloc[g.integers(0, len(d), len(d))], corr) for _ in range(n)], axis=0)
def median(d, corr=False):                                                   # no model: median of the ratio, scale 1, only stars with companion light below 0.5 percent
    d = d[d.companion_light < .005]; pl = d.parallax - (d.tentative_parallax_bias if corr else 0.); r = d.orbit_parallax / pl; m = r.median(); e = 1.2533 * 1.4826 * (r - m).abs().median() / len(d) ** .5; p = pl.mean(); return p, 1000 * p * (1 - m), 1000 * p * e
def mean(d):                                                                 # after the DR4 correction, scale 1, companion light as predicted times 0.9
    pl = d.parallax - d.tentative_parallax_bias; y = d.r + np.log(d.parallax / pl) + .9 * d.companion_light; w = 1 / (d.rel ** 2 + .012 ** 2); k = np.abs(y * np.sqrt(w)) < 3; u = (w / pl ** 2)[k]; return 1000 * (u * (-y * pl)[k]).sum() / u.sum(), 1000 / u.sum() ** .5
