"""Could the hot light belong to a FOURTH star, close to the pair but not on the measured orbit? Used by verify.py.
data/centre_pull.csv: how far a second point with 7% of the light pulls the centre that Gaia measures, against its offset along the scan. Measured by fitting one star to blends made from the line spread of Gaia's raw image windows (1,198 reference stars). Up to 20 mas it is 7% of the offset; at 100 mas and more the second point falls out of the core of the image and the pull drops."""
import os, numpy as np, pandas as pd, light as L; from scipy.optimize import least_squares
PULL = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'centre_pull.csv')); pull = lambda D: np.interp(D, PULL.offset_mas, PULL.pull_mas); PLX = 6.0623
def fit(b, y, j, starts):
    """orbit fit with all elements free (period 300 to 8000 days); returns chi2 (outliers softened)"""
    w = 1 / np.hypot(b.s.values, j); s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values; best = np.inf
    def f(p): X = L.design(b, np.exp(p[0]), p[1], p[2]) * w[:, None]; return y * w - X @ np.linalg.lstsq(X, y * w, rcond=None)[0]
    for P, e, ph in starts: r = least_squares(f, [np.log(P), e, ph], bounds=([np.log(300), 0, ph - 1], [np.log(8000), .97, ph + 1]), loss='soft_l1', f_scale=3., x_scale=[.01, .05, .05]); best = min(best, 2 * r.cost)
    return best
def still(b, j, o, c0, rho):
    """smallest rise of chi2 over 24 directions for a point that stands still"""
    return min(fit(b, b.w.values - pull(rho * np.cos(b.th.values - a)), j, [o]) for a in np.arange(24) * np.pi / 12) - c0
def orbits(b, j, o, c0, n, g, m4=1.16, mp=1.5):
    """fourth stars on random circular orbits of 13 to 60 au (even in log distance); inside about 13 au the inner orbit would not be stable (Mardling and Aarseth 2001). Pull of the light and curved motion of the pair are both included."""
    s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values; R = []
    for _ in range(n):
        a = 13 * (60 / 13) ** g.random(); ci, O, p0 = g.uniform(-1, 1), g.uniform(0, 2 * np.pi), g.uniform(0, 2 * np.pi); u = p0 + 2 * np.pi * np.sqrt((m4 + mp) / a ** 3) * t; x, y = a * np.cos(u), a * np.sin(u) * ci; E, N = (x * np.sin(O) + y * np.cos(O)) * PLX, (x * np.cos(O) - y * np.sin(O)) * PLX; D = E * s + N * c
        P, e, ph = o; R.append((a, np.hypot(E, N).min(), fit(b, b.w.values - pull(D) + m4 / (m4 + mp) * D, j, [o, (P * 1.3, e, ph), (P * .8, e, ph)]) - c0))
    return np.array(R)
