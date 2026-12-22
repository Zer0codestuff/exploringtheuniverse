"""Galactocentric kinematics of field giants (R0 = 8.178 kpc, z0 = 21 pc, solar motion 11.1, 248.5, 7.25 km/s); energy in galpy MWPotential2014 with the halo times 1.5 (virial mass 1.2e12 Msun)."""
import numpy as np, pandas as pd
import astropy.units as u, astropy.coordinates as ac
GC = ac.Galactocentric(galcen_distance=8.178 * u.kpc, z_sun=21 * u.pc, galcen_v_sun=ac.CartesianDifferential([11.1, 248.5, 7.25] * u.km / u.s))
def add(d, rv="radial_velocity"):
    c = ac.SkyCoord(ra=d.ra.values * u.deg, dec=d.dec.values * u.deg, distance=d.D.values * u.kpc, pm_ra_cosdec=d.pmra.values * u.mas / u.yr, pm_dec=d.pmdec.values * u.mas / u.yr, radial_velocity=d[rv].fillna(0).values * u.km / u.s).transform_to(GC)
    x, y, z = c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc); vx, vy, vz = (q.to_value(u.km / u.s) for q in (c.v_x, c.v_y, c.v_z)); R = np.hypot(x, y); d = d.copy()
    d["R"], d["z"], d["vR"], d["vphi"], d["vz"] = R, z, (x * vx + y * vy) / R, -(x * vy - y * vx) / R, vz; d["vtot"] = np.sqrt(vx ** 2 + vy ** 2 + vz ** 2); d["Lz"] = R * d.vphi; d["Lp"] = np.sqrt((y * vz - z * vy) ** 2 + (z * vx - x * vz) ** 2); d["toomre"] = np.sqrt(vx ** 2 + vz ** 2 + (d.vphi - 232.8) ** 2)
    from galpy.potential import MWPotential2014 as P, evaluatePotentials as ev
    pot = [P[0], P[1], P[2] * 1.5]; phi = ev(pot, R / 8., z / 8., phi=0., use_physical=False) * 220 ** 2; d["E"] = .5 * d.vtot ** 2 + phi; ok = d[rv].notna()
    for k in ("vR", "vphi", "vz", "vtot", "Lz", "Lp", "toomre", "E"): d.loc[~ok, k] = np.nan
    return d
