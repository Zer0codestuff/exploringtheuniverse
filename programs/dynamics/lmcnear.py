"""Young hypervelocity stars still close to the LMC. For every blue star: likelihood of the proper motion if it left the LMC centre (distance, speed and flight time marginalised) against the local halo background.
The mirror field (b -> -b, motions mirrored) has the same solar reflex and the same halo but no LMC: it gives the false-alarm rate. lmcnear.py [vmin]"""
import sys, glob, numpy as np, pandas as pd
import astropy.units as u; from astropy.coordinates import SkyCoord
K = 4.74047; DL, RV0, PM0 = 49.6, 262.2, (1.91, .229); L = SkyCoord(81.28, -69.78, unit="deg").galactic; L0, B0 = L.l.deg, L.b.deg
def vec(l, b): l, b = np.radians(l), np.radians(b); n = np.c_[np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)]; el = np.c_[-np.sin(l), np.cos(l), 0 * l]; eb = np.c_[-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)]; return n, el, eb
c = SkyCoord(81.28 * u.deg, -69.78 * u.deg, pm_ra_cosdec=PM0[0] * u.mas / u.yr, pm_dec=PM0[1] * u.mas / u.yr).galactic
n0, el0, eb0 = vec(np.array([L0]), np.array([B0])); VL = (RV0 * n0 + K * DL * (c.pm_l_cosb.value * el0 + c.pm_b.value * eb0))[0]; XL = DL * n0[0]        # heliocentric velocity and place of the LMC
def load(name):
    d = pd.concat([pd.read_parquet(f) for f in glob.glob(f"data/dynamics/lmc/{name}_*.parquet")], ignore_index=True); q = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg, pm_ra_cosdec=d.pmra.values * u.mas / u.yr, pm_dec=d.pmdec.values * u.mas / u.yr).galactic
    d["gl"], d["gb"], d["ml"], d["mb"] = q.l.deg, q.b.deg, q.pm_l_cosb.value, q.pm_b.value
    if name == "mir": d["gb"] *= -1; d["mb"] *= -1
    d["ep"] = np.sqrt((d.pmra_error**2 + d.pmdec_error**2) / 2) * np.where(d.ruwe > 1.2, 1.3, 1.05); n, el, eb = vec(d.gl.values, d.gb.values); d["th"] = np.degrees(np.arccos((n @ n0[0]).clip(-1, 1)))
    r = n - (n @ n0[0])[:, None] * 0 - n0[0] / (n @ n0[0])[:, None]; w = -(n0[0] - (n @ n0[0])[:, None] * n); w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(n, w)      # w: on the sky, away from the LMC
    pm = d.ml.values[:, None] * el + d.mb.values[:, None] * eb; s = VL @ w.T / K / DL, VL @ p.T / K / DL; d["rr"], d["rt"], d["sr"], d["st"] = (pm * w).sum(1), (pm * p).sum(1), s[0], s[1]; d["field"] = name; return d
def like(d, m=3000, vlo=500, vhi=1500, seed=1):
    """density of the observed (rr, rt) for stars from the LMC centre: distance along the line of sight with 1/r2, ejection speed log-uniform, luminosity of a B star"""
    g = np.random.default_rng(seed); out = np.zeros(len(d)); sx = np.zeros(len(d)); th = np.radians(d.th.values)
    for i in range(len(d)):
        s = DL * np.sin(th[i]); z = s * np.tan(g.uniform(-1.4, 1.4, m)); D = DL * np.cos(th[i]) + z; r = np.hypot(s, z); v = np.exp(g.uniform(np.log(vlo), np.log(vhi), m)); MG = d.phot_g_mean_mag.values[i] - .15 - 5 * np.log10(np.maximum(D, 1) * 100); ok = (D > 10) & (r < 60) & (MG < 1.7) & (MG > -3.5)
        if not ok.any(): continue
        a = d.sr.values[i] * DL / D + v * (DL * np.sin(th[i]) / r) / K / D; b = d.st.values[i] * DL / D; e2 = d.ep.values[i]**2 + .03**2
        f = np.exp(-((d.rr.values[i] - a)**2 + (d.rt.values[i] - b)**2) / 2 / e2) / 2 / np.pi / e2 * ok; out[i] = f.mean()
    return out
if __name__ == "__main__":
    d = pd.concat([load("lmc"), load("mir")], ignore_index=True); print(d.groupby("field").size().to_dict(), "LMC centre pm in galactic:", c.pm_l_cosb.value.round(3), c.pm_b.value.round(3)); d.to_parquet("data/dynamics/lmc/all.parquet")
