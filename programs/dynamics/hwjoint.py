"""Goal E: one kick strength for the inner orbits (4 to 30 yr) and the wide pairs? Inner start: circular, or the eccentricities of light white dwarfs at the same period (tides), or luminous companions"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import hwtest as T, hwwide as W; g = np.random.default_rng(3); S = np.array([.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8, 10])
d = pd.read_csv("nodes/heavy-white-dwarfs-eccentric-orbits/orbits.csv.gz"); d = d[(d.A / d.A_dr4 - 1).abs() < .1]; h = d[d.dark & d.M2_if_dark.between(.95, 1.2)]; l = d[d.dark & d.M2_if_dark.between(.55, .7)]; lum = d[(d.p_dark < .2) & d.M2_if_dark.between(.6, 1.2)]; m, _, _ = T.load(); a = T.acc(m, .95, 1.2, 4, 30)
def after(P, M, e0, sig, sudden=True):
    """kick at a random phase of an orbit with eccentricities e0; returns e of the bound ones"""
    n = len(e0); mm = g.uniform(0, 2 * np.pi, n); E = mm.copy()
    for _ in range(30): E -= (E - e0 * np.sin(E) - mm) / (1 - e0 * np.cos(E))
    k = np.sqrt(1 - e0**2); r = 1 - e0 * np.cos(E); X = np.c_[np.cos(E) - e0, k * np.sin(E), 0 * E]; V = np.c_[-np.sin(E) / r, k * np.cos(E) / r, 0 * E] + sig / (29.785 * (M / P)**(1 / 3)) * g.standard_normal((n, 3)); en = (V**2).sum(1) / 2 - 1 / r; ev = np.cross(V, np.cross(X, V)) - X / r[:, None]; return np.linalg.norm(ev, axis=1)[en < 0].clip(0, .999)
i = np.arange(len(h)); b = np.clip((h.e.values * 10).astype(int), 0, 9); R = {}
for nm, f in (("circular", lambda P: np.zeros(8000)), ("light white dwarfs at the same period", lambda P: g.choice(l.e[(np.log(l.P / P)).abs() < .35].values, 8000)), ("luminous companions", lambda P: g.choice(lum.e.values, 8000))):
    R[nm] = np.array([np.log(np.array([T.dens(np.histogram(after(P, M, f(P), s), T.BI)[0] + 0., a) for P, M in zip(h.P, h.M1 + h.M2_if_dark)])[i, b]).sum() for s in np.r_[.01, S]])
L0 = W.survive(.5, M=1.1); O = [(0, 0, 1.0), (1, 5, 6.5), (2, 14, 50.6), (3, 20, 81.6), (4, 25, 57.9), (5, 12, 43.8), (6, 7, 17.7)]; wide = lambda r, sc=1: sum(k * np.log(max(r[j] * x * sc, 1e-9)) - r[j] * x * sc for j, k, x in O); Q = np.array([W.survive(s, n=600000) / L0 for s in np.r_[.01, S]]); wl = np.array([wide(r) for r in Q]); wf = np.array([max(wide(r, c) for c in np.linspace(.3, 3, 60)) for r in Q])
print("heavy", len(h), "light", len(l), "luminous", len(lum)); print("spread [km/s]        ", *["%6.1f" % s for s in np.r_[0, S]])
for k, v in R.items(): print("inner, start %-12s" % k[:12], *["%6.1f" % x for x in v - max(x.max() for x in R.values())])
print("wide, equal birth rate ", *["%6.1f" % x for x in wl - wl.max()]); print("wide, free birth rate  ", *["%6.1f" % x for x in wf - wl.max()]); [print("sum, start %-14s" % k[:14], *["%6.1f" % x for x in v + wl - max((y + wl).max() for y in R.values())]) for k, v in R.items()]
