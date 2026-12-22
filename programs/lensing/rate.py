"""Expected number of dark-lens events per star of the store: density of isolated BHs, delta mass 10 Msun, u0 < 3, theta_E > 1 mas.
Uses catalogue parallaxes of the stars (Bayesian-free, 1/plx where S/N > 3, else photometric floor 0.1 mas)."""
import sys, os, glob, numpy as np, pyarrow.parquet as pq
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R + "/programs/allsky"]
from astropy.coordinates import SkyCoord; import astropy.units as u
T0 = 5.48; n0 = 1.0e-4     # pc^-3 at the Sun
f = sorted(glob.glob(R + "/data/allsky/stat/*.parquet")); f = f[::max(1, len(f) // 60)]; tot = 0; N = 0; H = {}
for p in f:
    s = pq.read_table(p.replace("/stat/", "/src/")); st = pq.read_table(p, columns=["plx", "eplx"]).to_pandas(); k = np.arange(0, len(st), 20)
    c = SkyCoord(s["ra0"].to_numpy()[k] * u.deg, s["dec0"].to_numpy()[k] * u.deg).galactic; l, b = c.l.rad, c.b.rad
    plx = np.maximum(st.plx.values[k], np.maximum(3 * st.eplx.values[k], .1)); DS = np.where(np.isfinite(plx), 1 / plx, 1.)
    x = (np.arange(40) + .5) / 40; DL = DS[:, None] * x; Rg = np.hypot(8.2 - DL * np.cos(b)[:, None] * np.cos(l)[:, None], DL * np.cos(b)[:, None] * np.sin(l)[:, None]); z = DL * np.sin(b)[:, None]
    for M in (1.4, 10.):
        n = n0 * (1. if M > 2 else 10.) * np.exp(-(Rg - 8.2) / 2.6) * np.exp(-abs(z) / .4) * 1e9; thE = np.sqrt(8.144 * M * (1 / DL - 1 / DS[:, None])); mu = np.hypot(5, 60 / 4.74 / DL) if M > 2 else np.hypot(5, 250 / 4.74 / DL)
        A = 2 * 3 * thE * mu * T0 * (np.pi / 180 / 3.6e6) ** 2 * (thE > 1); r = (n * DL ** 2 * A * (DS[:, None] / 40)).sum(1); H.setdefault(M, []).append(r.sum() / len(k))
    N += 1
print("events per star per file-average:", {m: np.mean(v) for m, v in H.items()}, " x 5.3e7 stars =", {m: round(np.mean(v) * 5.3e7, 2) for m, v in H.items()}, "files", N)
