"""Round 9b: error scale of DR4 proper motions from quasars near GD-1, by brightness and colour, along phi1 and phi2 of the stream. Stars of the stream are not used."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import gdmodel as g, ejorb as J
from scipy.optimize import minimize
def frame(d):
    """rotates motions, errors into the GD-1 frame"""
    a, e = np.radians(d.ra.values), np.radians(d.dec.values); r = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)]); pa = np.array([-np.sin(a), np.cos(a), 0 * a]); pd_ = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)]); x = g.RK @ r; f1, f2 = np.arctan2(x[1], x[0]), np.arcsin(x[2]); p = g.RK.T @ np.array([-np.sin(f1), np.cos(f1), 0 * f1]); c, s = (p * pa).sum(0), (p * pd_).sum(0)
    m1, m2 = c * d.pmra + s * d.pmdec, -s * d.pmra + c * d.pmdec; va, vd, k = d.pmra_error**2, d.pmdec_error**2, d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error; return np.degrees(f1), np.degrees(f2), m1.values, m2.values, np.sqrt(c * c * va + s * s * vd + 2 * c * s * k).values, np.sqrt(s * s * va + c * c * vd - 2 * c * s * k).values
def scale(m, e, two=False):
    """core error factor and extra scatter: normal core with 3 percent wide wing"""
    def f(p): s1 = np.sqrt((e * np.exp(p[0]))**2 + (np.exp(p[1]) if two else 0)**2); q = lambda s: np.exp(-.5 * ((m - p[2]) / s)**2) / s; w = 1 / (1 + np.exp(-p[3])); return -np.log((1 - w) * q(s1) + w * q(4 * s1)).sum()
    r = min((minimize(f, [0., l, 0., -4.], method="Nelder-Mead", options=dict(maxiter=2500, xatol=1e-4, fatol=1e-3)) for l in ((-4.5, -3.) if two else (0,))), key=lambda r: r.fun); return np.exp(r.x[0]), np.exp(r.x[1]) if two else 0, r.x[2], 1 / (1 + np.exp(-r.x[3])), r.fun
if __name__ == "__main__":
    d = pd.read_parquet("data/clusters/r10/qso.parquet"); d["ruwe"] = d.ruwe.fillna(9); from astropy_healpix import HEALPix; import astropy.units as u; h = HEALPix(4096, "nested").healpix_to_lonlat(d.source_id.values.astype("int64") >> 35); d["ra"], d["dec"] = h[0].to_value(u.deg), h[1].to_value(u.deg); print("quasars", len(d)); d["f1"], d["f2"], d["m1"], d["m2"], d["e1"], d["e2"] = frame(d); d["ok"] = (d.ruwe < 1.4) & ((d.parallax / d.parallax_error).abs() < 5) & (d.astrometric_excess_noise < 5)
    b = [15, 17.5, 18, 18.5, 19, 19.5, 20, 20.3]; o = d[d.ok]
    for lo, hi in zip(b[:-1], b[1:]): q = o[(o.g > lo) & (o.g <= hi)]; r = [scale(q[m].values, q[e].values) for m, e in (("m1", "e1"), ("m2", "e2"))]; print("G %.1f-%.1f n %5d median error %.3f | factor along %.3f across %.3f +- %.3f | mean motion across %+.4f mas/yr | wing %.3f" % (lo, hi, len(q), q.e2.median(), r[0][0], r[1][0], r[1][0] / np.sqrt(2 * len(q)), r[1][2], r[1][3]))
    q = o[(o.g > 17) & (o.g < 19.7)]; s = scale(q.m2.values, q.e2.values, True); print("factor and extra scatter fitted together: %.3f and %.4f mas/yr" % (s[0], s[1]))
    for l, w in (("near the stream |phi2| < 3", q.f2.abs() < 3), ("phi1 -60..-40", q.f1.between(-60, -40)), ("phi1 -40..-20", q.f1.between(-40, -20)), ("phi1 -20..0", q.f1.between(-20, 0)), ("bp_rp < 0.5", q.bp_rp < .5), ("bp_rp > 0.5", q.bp_rp > .5)): r = scale(q[w].m2.values, q[w].e2.values); print("%-28s n %5d factor across %.3f +- %.3f mean %+.4f" % (l, w.sum(), r[0], r[0] / np.sqrt(2 * w.sum()), r[2]))
