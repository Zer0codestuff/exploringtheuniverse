"""Predicted J2000 position of HD 15249 at past epochs from Gaia only (astrometry + velocities) and with Hipparcos, written BEFORE old catalogues were compared. Offsets in mas from Gaia DR4 (ra0, dec0). Compare: constant motion from Hipparcos to Gaia."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, hd15249 as Q
from hd7977 import ecc_anom
b = J.C.load(Q.S); t, s, c, w, sg = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values; X = J.F_.design(b, 1)
def el(q): cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); a, ci = q[3], q[4]; return a * (cw * cO - sw * sO * ci), a * (cw * sO + sw * cO * ci), a * (-sw * cO - cw * sO * ci), a * (-sw * sO + cw * cO * ci)
def off(q, y):
    y = np.atleast_1d(y) - 2017.5; A, B, F, G = el(q); P, e = np.exp(q[0]), q[1]
    def o(T): E = np.array([ecc_anom(2 * np.pi * x / P + q[2], e) for x in np.atleast_1d(T)]); x, z = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); return B * x + G * z, A * x + F * z
    u, v = o(t); W = 1 / np.hypot(sg, np.exp(q[10])); r = (w - q[11] * X[:, 2] - s * u - c * v) * W; Z = X[:, [0, 1, 3, 4]] * W[:, None]; p = np.linalg.lstsq(Z, r, rcond=None)[0]; g, h = o(y); return p[0] + p[2] * y + g, p[1] + p[3] * y + h
if __name__ == "__main__":
    d = pd.read_parquet(f"{J.C.RAW}/{Q.S}.parquet"); print("ra0 dec0", float(d.ra0.iloc[0]), float(d.dec0.iloc[0])); rng = np.random.default_rng(0); Y = np.array([1904, 1965, 1975, 1980, 1985, 1991.25, 1995, 1998, 2000, 2002, 2005, 2010])
    for k in ("GaiaastrometryRV", "Hipparcos"):
        H = np.load(f"data/dynamics/hd15249_{k}.npz")["H"]; H = H[rng.integers(len(H), size=800)]; O = np.array([off(q, Y) for q in H]); print(k)
        for j, y in enumerate(Y): print("  %.2f  dRA* %.1f [%.1f, %.1f]  dDec %.1f [%.1f, %.1f]" % (y, *np.percentile(O[:, 0, j], [50, 2.5, 97.5]), *np.percentile(O[:, 1, j], [50, 2.5, 97.5])))
