"""Round 9b: orbit of GD-1 and stream models. gdmodel.py orbit: fits the orbit to the binned published track (DR3 motions, DESI velocities)."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as J
from scipy.optimize import least_squares
O = "data/clusters/r10/"; RK = np.array([[-0.4776303088, -0.1738432154, 0.8611897727], [0.510844589, -0.8524449229, 0.111245042], [0.7147776536, 0.4930681392, 0.4959603976]])
SX = np.array([-8.122, 0, .0208]); SV = np.array([12.9, 245.6, 7.78]); RG = RK @ J.AG.T                                 # galactic axes to GD-1 axes
def base(p): return (RG.T @ np.array([np.cos(p[1]) * np.cos(p[0]), np.cos(p[1]) * np.sin(p[0]), np.sin(p[1])])), p
def to6(phi1, phi2, d, m1, m2, vr):
    """GD-1 angles (rad), kpc, reflex-corrected motions (mas/yr) and velocity to galactocentric state"""
    r = np.array([np.cos(phi2) * np.cos(phi1), np.cos(phi2) * np.sin(phi1), np.sin(phi2)]); p = np.array([-np.sin(phi1), np.cos(phi1), 0]); q = np.array([-np.sin(phi2) * np.cos(phi1), -np.sin(phi2) * np.sin(phi1), np.cos(phi2)])
    return np.r_[RG.T @ (r * d) + SX, RG.T @ (vr * r + J.k * d * (m1 * p + m2 * q))]
def obs(s):
    """galactocentric states (6, n) to phi1, phi2 (deg), kpc, motions (mas/yr) and velocity, both without the Sun's own motion"""
    x = RG @ (s[:3] - SX[:, None]); v = RG @ s[3:]; d = np.sqrt((x**2).sum(0)); f1, f2 = np.arctan2(x[1], x[0]), np.arcsin(x[2] / d); r = x / d; p = np.array([-np.sin(f1), np.cos(f1), 0 * f1]); q = np.array([-np.sin(f2) * np.cos(f1), -np.sin(f2) * np.sin(f1), np.cos(f2)])
    return np.degrees(f1), np.degrees(f2), d, (v * p).sum(0) / J.k / d, (v * q).sum(0) / J.k / d, (v * r).sum(0)
def pot(f, h): J.MOD["gd"] = ([J._hern(5e9, 1.), J._hern(1.71e9, .07), J._nfw(5.4e11 * f, h)], (6.8e10, 3., .28))
def track():
    m = pd.read_parquet(O + "stars.parquet"); m = m[(m.P_THIN > .5) & m.phi1.between(-65, 10)]; g = m.groupby(pd.cut(m.phi1, np.arange(-65, 11, 7.5)), observed=True); t = g[["phi1", "phi2", "PM_PHI1", "PM_PHI2", "VGSR", "DISTMOD"]].median(); t["n"] = g.size(); return t[t.n > 5]
def path(p, T=60):
    pot(np.exp(p[5]), 15.62); s = to6(np.radians(-30.), p[0], p[1], p[2], p[3], p[4])[:, None]; a = J.run(s, -T, .5, "gd")[1][::-1, :, 0]; b = J.run(s, T, .5, "gd")[1][1:, :, 0]; return s, np.vstack([a, b]).T
if __name__ == "__main__" and sys.argv[1] == "orbit":
    t = track()
    def res(p):
        o = obs(path(p)[1]); i = np.argsort(o[0]); f = lambda k: np.interp(t.phi1, o[0][i], o[k][i]); d = 10**(t.DISTMOD.values / 5 - 2)
        return np.r_[(f(1) - t.phi2) / .1, (f(2) - d) / (.03 * d), (f(3) - t.PM_PHI1) / .07, (f(4) - t.PM_PHI2) / .05, (f(5) - t.VGSR) / 1.5, p[5] / .3]
    r = least_squares(res, [0., 8., -6.8, -.05, -65., 0.], x_scale=[.01, .3, .2, .1, 5, .1]); print(r.x, "chi2 %.1f for %d numbers" % (2 * r.cost, len(r.fun))); print(np.round(r.fun[:-1].reshape(5, -1), 1)); s, a = path(r.x, 1200); R_ = np.sqrt((a[:3]**2).sum(0)); print("peri %.1f apo %.1f kpc, |z|max %.1f, Lz %.0f" % (R_.min(), R_.max(), abs(a[2]).max(), (s[0] * s[4] - s[1] * s[3])[0])); json.dump(list(r.x), open(O + "orbit.json", "w"))
