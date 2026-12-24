"""Round 10: streams: frames, tables. phi1 along, phi2 across; frames from published end points (Shipp+ 2018) or pole (C-19, Ibata+ 2024)."""
import numpy as np, pandas as pd
O = "data/clusters/r11/"; K = 4.740470464
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]]); SUN = AG.T @ np.array([12.9, 245.6, 7.78])
u = lambda a, b: np.array([np.cos(np.radians(b)) * np.cos(np.radians(a)), np.cos(np.radians(b)) * np.sin(np.radians(a)), np.sin(np.radians(b))])
END = {"Phoenix": ((20.1, -55.3), (27.9, -42.7)), "Indus": ((323.7, -50.7), (352.0, -64.8)), "Jhelum": ((321.2, -45.1), (4.7, -51.7)), "ATLAS": ((9.3, -20.9), (30.7, -33.2)), "Aliqa": ((31.7, -31.5), (40.6, -38.3))}
DM = {"Phoenix": (16.26, .008), "Indus": (15.90, -.016), "Jhelum": (15.4, 0.), "ATLAS": (16.67, -.034), "Aliqa": (16.67, -.034)}            # Li+ 2022, their phi1
def rot(n):
    if n == "C-19":                                                        # rotation that turns the published places into the published phi1, phi2
        c = pd.read_parquet(O + "c19.parquet"); c = c[c.kind == "ms"]; X, Y = u(c.TARGET_RA.values, c.TARGET_DEC.values), u(c.phi1.values, c.phi2.values); U, _, Vt = np.linalg.svd(Y @ X.T); return U @ np.diag([1, 1, np.linalg.det(U @ Vt)]) @ Vt
    a, b = u(*END[n][0]), u(*END[n][1]); z = np.cross(a, b); z /= np.linalg.norm(z); x = a + b; x /= np.linalg.norm(x); return np.array([x, np.cross(z, x), z])
def frame(ra, dec, R):
    r = R @ u(np.asarray(ra, float), np.asarray(dec, float)); return np.degrees(np.arctan2(r[1], r[0])), np.degrees(np.arcsin(r[2]))
def motion(d, R, f=1.):
    """phi1, phi2, motions and errors (mas/yr) along and across, and their covariance"""
    a, e = np.radians(d.ra.values), np.radians(d.dec.values); pa = np.array([-np.sin(a), np.cos(a), 0 * a]); pd_ = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)]); f1, f2 = frame(d.ra, d.dec, R); x = np.radians(f1); p = R.T @ np.array([-np.sin(x), np.cos(x), 0 * x]); c, s = (p * pa).sum(0), (p * pd_).sum(0); va, vd, k = d.pmra_error**2, d.pmdec_error**2, d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error
    return f1, f2, (c * d.pmra + s * d.pmdec).values, (-s * d.pmra + c * d.pmdec).values, f * np.sqrt(c * c * va + s * s * vd + 2 * c * s * k).values, f * np.sqrt(s * s * va + c * c * vd - 2 * c * s * k).values, f * f * ((vd - va) * c * s + k * (c * c - s * s)).values
def sun(f1, f2, R):
    """motion of the Sun on the axes along, across, line of sight (km/s)"""
    a, b = np.radians(f1), np.radians(f2); V = R @ SUN; return np.array([-np.sin(a), np.cos(a), 0 * a]).T @ V, np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]).T @ V, np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]).T @ V
def table(n):
    d = pd.read_parquet(O + "dr4.parquet")
    if n == "C-19": c = pd.read_parquet(O + "c19.parquet"); c = c[c.kind == "ms"]; c = pd.DataFrame(dict(id=c.GAIA_SOURCE_ID.astype("int64"), V=c.VRAD, eV=c.VRAD_ERR, feh=c.FEH, efeh=c.FEH_ERR, prob=c.stream_prob, dm=c.dist_mod, p1=c.phi1, p2=c.phi2))
    else: c = pd.read_parquet(O + "s5.parquet"); c = c[c.stream.str.lower() == n.lower()]; c = pd.DataFrame(dict(id=c.gaia_source_id.astype("int64"), V=c.vel_calib, eV=c.vel_calib_std, feh=c.feh50, efeh=c.feh_calib_std))
    return c.sort_values("eV").drop_duplicates("id").merge(d, left_on="id", right_on="source_id")
