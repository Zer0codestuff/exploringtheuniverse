"""Probability that a DR4 radial velocity is right for a star that seems to head straight at (or from) the Sun.
True velocities follow the local velocity distribution given zero sky motion; wrong ones are flat over +-900 km/s with a rate f(S/N, DPAC outlier probability, transits) fitted to 184,400 unselected stars (rvcal.py)."""
import glob, os, sys, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from scipy.optimize import minimize
import galorb
D = "data/dynamics/"; COMP = [(.885, (35, 20, 16), 15), (.11, (67, 38, 35), 46), (.005, (160, 90, 90), 220)]; SUN = np.array([11.1, 12.24, 7.25])       # weight, (sU, sV, sW), asymmetric drift: thin, thick, halo


def gdir(l, b): l, b = np.radians(l), np.radians(b); return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)


def lnDF(v):                                                    # v heliocentric (..., 3) km/s
    s = 0
    for w, sg, va in COMP: u = v + SUN + np.array([0, va, 0]); s = s + w * np.exp(-.5 * ((u / np.array(sg)) ** 2).sum(-1)) / np.prod(sg)
    return np.log(s + 1e-300)


def g_radial(l, b, rv, vtan=None):
    """Density [1/(km/s)] of the radial velocity of a real star in this direction whose tangential velocity is ~0."""
    x = np.arange(-600, 601, 3.); r = gdir(np.asarray(l), np.asarray(b)); n = np.exp(lnDF(x[None, :, None] * r[:, None, :])).sum(1) * 3; return np.exp(lnDF(np.asarray(rv)[:, None] * r)) / n


def marg(l, b, rv):
    r = gdir(np.asarray(l), np.asarray(b)); s = 0
    for w, sg, va in COMP: m = -(r @ (SUN + np.array([0, va, 0]))); sd = np.sqrt((r ** 2 * np.array(sg) ** 2).sum(1)); s = s + w * np.exp(-.5 * ((rv - m) / sd) ** 2) / sd / np.sqrt(2 * np.pi)
    return s


def feat(sn, po, nt): return np.stack([np.ones(len(sn)), np.log(np.clip(sn, .3, 100)), np.log(np.clip(sn, .3, 100)) ** 2, np.sqrt(np.clip(po, 0, 1)), np.log(np.clip(nt, 2, 60) / 10)], 1)
def fout(c, *a): return 1 / (1 + np.exp(-(feat(*a) @ c)))


if __name__ == "__main__":
    d = pd.concat(pd.read_parquet(f) for f in glob.glob(D + "rvcal/*.parquet")); d["po"] = d.rv_single_outlier_probability.fillna(.2); m = marg(d.l, d.b, d.radial_velocity.values); X = feat(d.rv_expected_sig_to_noise.values, d.po.values, d.rv_nb_transits.values); ok = np.isfinite(X).all(1) & np.isfinite(m); X, m, rv = X[ok], m[ok], d.radial_velocity.values[ok]
    def nll(c): f = 1 / (1 + np.exp(-(X @ c))); return -np.log(f / 1800 + (1 - f) * m + 1e-12).sum()
    r = minimize(nll, [-4, -1.5, 0, 1, 0], method="Nelder-Mead", options=dict(maxiter=4000, fatol=.01)); c = r.x; np.save(D + "rvrel.npy", c); f = 1 / (1 + np.exp(-(X @ c))); print("coefficients", c.round(2), "expected |v|>300 from wrong velocities %.0f, seen %d" % ((f * 2 / 3).sum(), (np.abs(rv) > 300).sum()))
    sn = d.rv_expected_sig_to_noise.values[ok]
    for a, b in ((0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, 1e9)): k = (sn >= a) & (sn < b); print("S/N %g-%g: wrong rate %.4f, from |v|>300 count %.4f" % (a, b, f[k].mean(), 1.5 * (np.abs(rv[k]) > 300).mean()))
    e = pd.read_parquet(D + "enc_mc.parquet"); e["pwrong"] = fout(c, e.rv_expected_sig_to_noise.fillna(1).values, e.rv_single_outlier_probability.fillna(.2).values, e.rv_nb_transits.fillna(5).values)
    g = g_radial(e.l.values, e.b.values, e.radial_velocity.values); e["preal"] = (1 - e.pwrong) * g / ((1 - e.pwrong) * g + e.pwrong / 1800); e[["source_id", "pwrong", "preal"]].to_parquet(D + "census_preal.parquet")
    q = e[e.d50 < 1]; print("published-style list d50 < 1:", len(q), "expected real %.1f" % q.preal.sum(), "| G_RVS > 14 or missing: %d, expected real %.1f" % ((~(q.grvs_mag <= 14)).sum(), q.preal[~(q.grvs_mag <= 14)].sum())); print("P(real) > 0.9: %d, 0.1 to 0.9: %d, < 0.1: %d" % ((q.preal > .9).sum(), q.preal.between(.1, .9).sum(), (q.preal < .1).sum()))
