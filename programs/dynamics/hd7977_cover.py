"""Coverage: inject random companion orbits on HD 7977's real epochs, run the same posterior, check the truth's credible rank. Usage: SEED N"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hd7977b as H, hd7977 as h7
seed, N = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(100 + seed); D0 = h7.data(True)
h, ed = H.gprior(rng); out = []
while len(out) < N:
    P = 10 ** np.clip(rng.normal(5.03, 2.28) - 2.5626, 0.3, 4); e = rng.uniform(0, .95); ph, om, Om = rng.uniform(0, 2 * np.pi, 3); I = rng.uniform(-1, 1)
    q = rng.uniform(.02, .95); a = 13.29 * q * h7.M1 / (h7.M1 * (1 + q)) ** (2 / 3) * P ** (2 / 3) * (1 - q ** 4.5 / (1 + q ** 4.5) * (1 + q) / q); t, th, w, sg, X = D0
    co, so, cO, sO = np.cos(om), np.sin(om), np.cos(Om), np.sin(Om); E = np.array([h7.ecc_anom(2 * np.pi * x / P + ph, e) for x in t]); x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    o = a * (((co * sO + so * cO * I) * x + (-so * sO + co * cO * I) * y) * np.sin(th) + ((co * cO - so * sO * I) * x + (-so * cO - co * sO * I) * y) * np.cos(th))
    mu = np.array([0, 0, 13.24, *rng.normal(0, 1.5, 2)]); W = X @ mu + o + rng.standard_normal(len(t)) * sg
    r5 = np.linalg.lstsq(X / sg[:, None], W / sg, rcond=None); c5 = r5[1][0]; X7 = np.column_stack([X, t ** 2 * np.sin(th), t ** 2 * np.cos(th)]); c7 = np.linalg.lstsq(X7 / sg[:, None], W / sg, rcond=None)[1][0]
    if not (c5 - c7 > 60 and c7 < 110): continue            # acceleration-type binaries like the real one
    H.data = lambda *_a, W=W: (t, th, W, sg, X); O, n1, n2, _ = H.posterior(40000, seed=seed * 1000 + len(out), rvs="none", nout=4000)
    out.append([np.mean(O[:, 3] < mu[3]), np.mean(O[:, 4] < mu[4]), n2, P])
np.save(f"{h7.ROOT}/data/dynamics/cover_{seed}.npy", out)
