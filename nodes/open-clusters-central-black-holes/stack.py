"""Central dark mass in stacked star clusters. A cluster: stars spread like a Plummer sphere with the half-number radius a, isotropic motions, a point mass with the fraction f of the mass.
Each star: chance of its two velocity components for all depths z in the cluster; a narrow part (single stars) and four wider parts (binaries, field stars) whose shares are free in 7 radial ranges.
The mass of each cluster is free (averaged over a grid)."""
import numpy as np
G, K = 4.30091e-3, 4.740470463
_u = np.geomspace(1e-3, 300, 4000); _n = (1 + _u * _u) ** -2.5; _y = _n / _u ** 2
_B = np.r_[np.cumsum((.5 * (_y[1:] + _y[:-1]) * np.diff(_u))[::-1])[::-1], 0] / _n
stars_part = lambda r: 1 / 6 / np.sqrt(1 + r * r)                             # squared speed (one direction) in G M / a: from the stars, from the point mass
point_part = lambda r: np.interp(r, _u, _B)
MQ = np.geomspace(.1, 40, 20); FG = np.array([0, .005, .01, .02, .04, .07, .11, .16, .25]); WIDE = (.15, .5, 1.6, 5.); RB = np.array([0, .12, .25, .45, .8, 1.4, 2.5, 1e9])
def depth(R): t = np.linspace(-1.55, 1.55, 3001); c = np.cumsum(np.cos(t) ** 3); c /= c[-1]; return np.sqrt(1 + R * R)[:, None] * np.tan(np.interp((np.arange(14) + .5) / 14, c, t))[None]
def groups(s): i = s.cluster.values; return np.r_[0, np.cumsum(i[1:] != i[:-1])]
def chances(s, fg=FG):
    R = s.R.values; z = depth(R); r = np.sqrt(R[:, None] ** 2 + z ** 2); A = stars_part(r); B = point_part(np.sqrt(r ** 2 + 2 * s.centre_error.values[:, None] ** 2)); base = (G * s.mass / s.a).values[:, None]; e2 = (s.e.values ** 2)[:, None]; d2 = (s.v1.values[:, None] - s.depth_shift.values[:, None] * z) ** 2 + s.v2.values[:, None] ** 2; P = np.empty((len(fg), len(MQ), len(s), 5), "f4")
    for i, f in enumerate(fg):
        for j, q in enumerate(MQ):
            S = q * base * ((1 - f) * A + f * B) + e2
            for k, x in enumerate((0.,) + WIDE): H = S + x * x; P[i, j, :, k] = (np.exp(-.5 * d2 / H) / H).mean(1)
    return P
def fit(s, fg=FG):
    """log likelihood for each f, with shares, widths and cluster masses fitted at that f"""
    gi = groups(s); st = np.r_[0, np.flatnonzero(np.diff(gi)) + 1]; k = np.digitize(s.R, RB) - 1; n = np.bincount(k, minlength=7); b = np.full(7, .25, "f4"); h = np.full(4, .25, "f4"); O = []
    for Pi in chances(s, fg):
        l0 = -1e99
        for it in range(60):
            J = Pi[:, :, 1:] * (b[k][:, None] * h); W = Pi[:, :, 0] * (1 - b[k]) + J.sum(2) + 1e-30; C = np.add.reduceat(np.log(W), st, axis=1); m = C.max(0); q = np.exp(C - m); l = (m + np.log(q.mean(0))).sum(); q /= q.sum(0)
            if l - l0 < .02 and it > 5: break
            l0 = l; r = (J / W[:, :, None] * q[:, gi][:, :, None]).sum(0); b = np.clip((np.bincount(k, r.sum(1), 7) + .2) / (n + 1), .001, .98).astype("f4"); h = ((r.sum(0) + .1) / (r.sum() + .4)).astype("f4")
        O.append((l, b.copy(), h.copy(), np.exp(np.log(MQ) @ q)))
    return O
def peak(v, e, n=300):
    """centre of the narrow velocity peak of one cluster: narrow round peak plus broad round field with its own centre (two dimensions, so the choice of axes does not matter)"""
    d = np.hypot(*(v[:, None] - v[None]).transpose(2, 0, 1)); m = v[(np.exp(-.5 * (d / .4) ** 2)).sum(1).argmax()].copy(); mf, s, sf, w = np.median(v, 0), .4, 3., .7
    for _ in range(n):
        S, F = s * s + e * e, sf * sf + e * e; A = w * np.exp(-.5 * ((v - m) ** 2).sum(1) / S) / S; B = (1 - w) * np.exp(-.5 * ((v - mf) ** 2).sum(1) / F) / F; r = A / (A + B + 1e-300); g = r / S; m1 = (g[:, None] * v).sum(0) / g.sum(); mf = ((1 - r)[:, None] * v).sum(0) / max((1 - r).sum(), 1e-9)
        s = np.sqrt(max((r * (((v - m1) ** 2).sum(1) / 2 - e * e)).sum() / r.sum(), .01)); sf = np.clip(np.sqrt(((1 - r) * ((v - mf) ** 2).sum(1) / 2).sum() / max((1 - r).sum(), 1e-9)), 1., 8.); w = np.clip(r.mean(), .05, .98); stop = np.hypot(*(m1 - m)) < 1e-6; m = m1
        if stop: break
    return m, mf - m
def centre_velocity(s, field=False):
    """subtract the velocity of the narrow peak of each cluster (stars inside 2 a); field=True: also return the drift of the broad part"""
    s = s.copy(); V = np.c_[s.v1.values, s.v2.values]; R, e = s.R.values, s.e.values; D = {}
    for c, j in s.groupby("cluster").indices.items(): k = j[R[j] < 2]; m, D[c] = peak(V[k], e[k]); V[j] -= m
    s["v1"], s["v2"] = V.T; return (s, D) if field else s
PA = np.array([.12, .25, .5, 1., 2., 4.])
def spheres(R, m):
    from scipy.optimize import nnls
    e = np.r_[0, np.geomspace(.06, 6, 28)]; N = np.histogram(R, e, weights=m)[0]; s = np.sqrt(np.histogram(R, e, weights=m ** 2)[0] + 1); M = np.c_[tuple(np.diff(e ** 2 / (e ** 2 + a ** 2)) for a in PA) + (np.pi * np.diff(e ** 2) / 113,)]; w = nnls(M / s[:, None], N / s)[0][:-1]; return w / w.sum()
def profile(t, remnants=None):
    """squared speed (one direction) in G M / a against r without a point mass. Mass spread like the star counts (remnants=None), or like the visible stellar masses with a share of white dwarfs that follow the heaviest fifth of the stars"""
    R, m = t.R.values, t.star_mass.values; n = w = spheres(R, np.ones(len(R)))
    if remnants is not None: h = m > np.quantile(m, .8); w = (1 - remnants) * spheres(R, m) + remnants * spheres(R[h], m[h])
    u = np.geomspace(1e-3, 60, 3000); nu = sum(x / a ** 3 * (1 + (u / a) ** 2) ** -2.5 for x, a in zip(n, PA)); y = nu * sum(x * u ** 3 / (u ** 2 + a ** 2) ** 1.5 for x, a in zip(w, PA)) / u ** 2; return u, np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(u))[::-1])[::-1], 0] / nu
def artificial(s, f, o, seed, profile=None, drift=None):
    """same stars and places, new velocities; the dark mass sits off the assumed centre by the centre error"""
    g = np.random.default_rng(seed); n = len(s); gi = groups(s); off = g.normal(size=(gi.max() + 1, 3))[gi] * s.centre_error.values[:, None]; Z = depth(s.R.values); z = Z[np.arange(n), g.integers(0, 14, n)]; x, y = s.R * np.cos(s.angle), s.R * np.sin(s.angle); r = np.sqrt(s.R ** 2 + z ** 2).values; rd = np.sqrt((x - off[:, 0]) ** 2 + (y - off[:, 1]) ** 2 + (z - off[:, 2]) ** 2).values; A = stars_part(r) if profile is None else np.interp(r, *profile)
    b, h = o[1], o[2].astype(float); S = o[3][gi] * G * s.mass.values / s.a.values * ((1 - f) * A + f * point_part(np.maximum(rd, .003))) + s.e.values ** 2; w = g.random(n) < b[np.digitize(s.R, RB) - 1]; k = g.choice(4, n, p=h / h.sum()); S = S + w * np.array(WIDE)[k] ** 2; v = g.normal(size=(n, 2)) * np.sqrt(S)[:, None]
    if drift is not None: v += np.array([drift[c] for c in s.cluster.values]) * (w & (k >= 2))[:, None]          # field stars stream past the cluster
    t = s.copy(); t["v1"], t["v2"] = v[:, 0] + s.depth_shift * z, v[:, 1]; return centre_velocity(t)
