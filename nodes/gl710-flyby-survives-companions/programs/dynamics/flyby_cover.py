"""Coverage of flyby.py: synthetic Gl 710 systems with companions from the prior (no acceleration visible in half of them), same epochs, noise and Hipparcos error. The systemic motion is set so that the observed DR4 motion equals that of Gl 710 (flat prior on systemic motion). Usage: flyby_cover.py A B"""
import sys, os, numpy as np; sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), '.']
from gdr4 import fit; import flyby as Y, gl710, cdnraw as C, epinj as I, galorb
k, hip = gl710.cfg(); b0 = C.load(k["sid"]); R = []; plx = 52.39; m = .62
for s in range(int(sys.argv[1]), int(sys.argv[2])):
    rng = np.random.default_rng([9, s]); b = b0.copy(); q = rng.uniform(.02, 1); P = 1e9
    while not 30 < P < 1e5: P = 10 ** rng.normal(5.03, 2.28) / 365.25
    e, w, O, ci, ph = rng.uniform(0, .95), *rng.uniform(0, 2 * np.pi, 2), rng.uniform(-1, 1), rng.uniform(); f = I.LF(q * m) / I.LF(m) if q * m > I.MM.min() else 0; a1 = (m * (1 + q) * P ** 2) ** (1 / 3) * abs(q / (1 + q) - f / (1 + f)) * plx
    T = np.r_[b.t.values, hip[0]]; X, Z = (v[0] for v in I.xy(*(np.array([v]) for v in (P, e, w, O, ci, ph, a1)), T)); y = b.copy(); y['w'] = np.sin(b.th) * X[:-1] + np.cos(b.th) * Z[:-1]; g = fit.linear(y, 1, jitter=.02)['p']; pm = np.array([-.431 - g['pmra'], -.097 - g['pmdec']]); dx, dy = X + pm[0] * T, Z + pm[1] * T; o = dx[:-1].mean(), dy[:-1].mean(); dx, dy = dx - o[0], dy - o[1]
    # recentre the fast linear term only through the free parameters: flat priors make this harmless
    b["w"] = np.sin(b.th) * dx[:-1] + np.cos(b.th) * dy[:-1] + b.fw * plx + rng.normal(size=len(b)) * np.hypot(b.s, .02); h = (hip[0], dx[-1] + rng.normal(0, hip[3]), dy[-1] + rng.normal(0, hip[4]), hip[3], hip[4])
    t, d, v = galorb.perihelion(k["ra"], k["dec"], plx + k["zp"], pm[0], pm[1], k["rv"]); r = Y.run(**k, hip=h, n=120000, seed=s, pmin=30, load=lambda x: b, jit=.02, nout=8000, verbose=False); R.append((np.mean(r["d"] < d[0]), r["neff"], r["acc_sig"])); np.save(f"data/dynamics/flyby_cover2_{sys.argv[1]}.npy", np.array(R))
