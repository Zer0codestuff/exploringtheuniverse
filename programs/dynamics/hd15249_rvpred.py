"""Predicted heliocentric velocity of HD 15249 at past dates, written BEFORE any archival velocity was looked at. Output data/dynamics/hd15249_rvpred.txt"""
import sys, numpy as np
sys.path[:0] = ["programs/dynamics", "."]
import joint as J
from hd7977 import ecc_anom
def vel(H, y):
    P, e, a, ci, om = np.exp(H[:, 0]), H[:, 1], H[:, 3], H[:, 4], H[:, 5]; K = J.VK * 2 * np.pi / P * a / H[:, 11] / H[:, 8] * np.sqrt(1 - ci ** 2); E = np.array([ecc_anom(2 * np.pi * (y - 2017.5) / p + f, x) for p, f, x in zip(P, H[:, 2], e)]); return H[:, 7] + K * (-np.sin(E) * np.sin(om) + np.sqrt(1 - e * e) * np.cos(E) * np.cos(om)) / (1 - e * np.cos(E))
if __name__ == "__main__":
    rng = np.random.default_rng(0); print("year | Gaia+RV+Hipparcos 2.5/50/97.5 | Gaia+RV only")
    C = {k: np.load(f"data/dynamics/hd15249_{k}.npz")["H"] for k in ("Hipparcos", "GaiaastrometryRV")}; C = {k: h[rng.integers(len(h), size=1500)] for k, h in C.items()}
    for y in list(range(1970, 2028, 2)) + [2017.5]: print(y, *("%7.2f %7.2f %7.2f |" % tuple(np.percentile(vel(h, y), [2.5, 50, 97.5])) for h in C.values()))
