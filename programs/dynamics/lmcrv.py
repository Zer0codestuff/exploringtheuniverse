"""Stars with a radial velocity: did they leave the LMC (or SMC) centre? Straight-line start, then orbits in the Milky Way + LMC + SMC model. For each star scan the distance; the closest passage to each centre and its time follow."""
import sys, glob, numpy as np, pandas as pd, astropy.units as u; from astropy.coordinates import SkyCoord, Galactocentric
sys.path[:0] = ["programs/dynamics"]; import lmcnear as N
import lmcmodel as M
def orbit(ra, dec, D, a, b, rv, n=300):
    """closest passage to the LMC and SMC centres for arrays of distances; returns dmin, t, relative speed for each"""
    c = SkyCoord(ra * u.deg, dec * u.deg, distance=D * u.kpc, pm_ra_cosdec=a * u.mas / u.yr, pm_dec=b * u.mas / u.yr, radial_velocity=rv * u.km / u.s).transform_to(Galactocentric()); x = c.cartesian.xyz.to_value(u.kpc).T.copy(); v = c.velocity.d_xyz.to_value(u.km / u.s).T.copy(); dt = M.dt; R = []
    f = lambda y, j: M.acc(y) + M.acl(y - M.P[j], M.ML) + M.acl(y - M.S[j], M.MS, 2.)
    for i in range(n): R.append((np.linalg.norm(x - M.P[i], axis=1), np.linalg.norm(x - M.S[i], axis=1), np.linalg.norm(v - M.W[i], axis=1), np.linalg.norm(v - M.U[i], axis=1))); v -= .5 * dt * M.KP * f(x, i); x -= dt * M.KP * v; v -= .5 * dt * M.KP * f(x, i + 1)
    R = np.array(R); o = []
    for k in (0, 1): i = R[:, k].argmin(0); j = np.arange(R.shape[2]); o += [R[i, k, j], i * dt, R[i, k + 2, j]]
    return o
if __name__ == "__main__":
    s = pd.read_parquet("data/dynamics/lmc/boss.parquet"); d = N.load("lmc"); d = d.drop_duplicates("source_id").merge(s[["gaia_dr3_source_id", "snr", "v_rad", "e_v_rad", "n_visits"]], left_on="source_id", right_on="gaia_dr3_source_id"); d = d[(d.v_rad > -900) & (d.e_v_rad < 60) & (d.ruwe < 1.4)]; f = 1 / np.cos(np.radians(d.th)); d["x"], d["y"] = d.rr - d.sr * f, d.rt - d.st * f; d["vt"] = np.hypot(d.x, d.y) * N.K * N.DL / f; d["phi"] = np.degrees(np.arctan2(d.y, d.x)); n, _, _ = N.vec(d.gl.values, d.gb.values); d["vl"] = n @ N.VL; d["dv"] = d.v_rad - d.vl
    print(len(d), "blue BOSS stars with DR4 motion, th > 5:", (d.th > 5).sum()); z = d[(d.th > 5) & (d.vt > 120) & (d.v_rad > 100)].copy(); g = np.random.default_rng(1); O = []
    for r in z.itertuples():
        k = 3000; D = np.exp(g.uniform(np.log(15), np.log(110), k)); e = r.ep; q = orbit(np.full(k, r.ra), np.full(k, r.dec), D, r.pmra + g.normal(0, e, k), r.pmdec + g.normal(0, e, k), r.v_rad + g.normal(0, max(r.e_v_rad, 10), k)); MG = r.phot_g_mean_mag - .2 - 5 * np.log10(D * 100); i = np.lexsort((q[0],))[:30]; j = np.lexsort((q[3],))[:30]
        O.append(dict(source_id=r.source_id, lmin=np.median(q[0][i]), lD=np.median(D[i]), lt=np.median(q[1][i]), lv=np.median(q[2][i]), pL=(q[0] < 2).mean(), smin=np.median(q[3][j]), sD=np.median(D[j]), stt=np.median(q[4][j]), sv=np.median(q[5][j]), pS=(q[3] < 2).mean(), MGl=np.median(MG[i])))
    z = z.merge(pd.DataFrame(O), on="source_id"); z.to_parquet("data/dynamics/lmc/rv.parquet"); pd.set_option("display.width", 300); print(z.sort_values("vt", ascending=False)[["source_id", "ra", "dec", "th", "phot_g_mean_mag", "bp_rp", "teff", "vt", "phi", "v_rad", "e_v_rad", "dv", "snr", "lmin", "lD", "lt", "lv", "MGl", "pL", "smin", "sD", "stt", "sv", "pS"]].round(2).to_string())
