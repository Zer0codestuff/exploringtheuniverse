"""Goal K, channel 'single very accelerated stars': expected number of stars whose path is bent by a passing dark lens so strongly that no double star can do it, if all dark matter were lenses of one mass.
For every star of the 100 random pixels: sum over lens distance of (rho / M) D^2 dD * area of the sky around the star in which the lens makes a deviation from uniform motion (rms over the 5.5 yr of DR4) above
s = max(k sigma, 3 AU / distance of the star), sigma = 1.59 yr * pm error (error of a mean deviation), k = 10. Area found by direct integration of the exact image path on a grid of lens places. python wandersingle.py [k] [AU]"""
import sys; sys.path.insert(0, 'programs/lensing'); sys.argv, a = ['x', 'none', 'x'], sys.argv; import numpy as np, pandas as pd, wanderfc as F, wanderlib as W, numba as nb; from astropy.coordinates import SkyCoord
KS, AUM = float(a[1]) if len(a) > 1 else 10., float(a[2]) if len(a) > 2 else 3.; A = dict(bulge=398, disc=6765, lmc=79, smc=29, high=33983); rg = np.random.default_rng(3); PIX = .05245; T = np.linspace(-2.75, 2.75, 23); G = [0, 16, 18, 19, 20, 22]
@nb.njit(cache=True)
def nonlin(x, y, tE, m, t):
    """rms deviation (in units of the length unit used) of the bending from uniform motion; lens passes the star at (x + m t, y)"""
    n = len(t); sx = np.empty(n); sy = np.empty(n)
    for i in range(n):
        u = x + m * t[i]; r = np.sqrt(u * u + y * y) + 1e-9; d = .5 * (np.sqrt(r * r + 4 * tE * tE) - r); sx[i] = d * u / r; sy[i] = d * y / r
    tt = (t * t).sum(); a = sx.mean(); b = (sx * t).sum() / tt; c = sy.mean(); d = (sy * t).sum() / tt; return np.sqrt(((sx - a - b * t) ** 2 + (sy - c - d * t) ** 2).mean())
@nb.njit(cache=True)
def area(tE, m, smin, t):
    """area (mas^2) of lens places with a deviation above each smin; logarithmic grid in the closest distance, linear along the path"""
    o = np.zeros(len(smin)); L = m * 5.5; ys = np.exp(np.linspace(np.log(tE * 1e-3 + 1e-3), np.log(max(tE, L) * 60 + 10), 70)); dl = np.log(ys[1] / ys[0])
    for y in ys:
        w = L + 12 * y; nx = 80; dx = 2 * w / nx
        for i in range(nx):
            s = nonlin(-w + (i + .5) * dx, y, tE, m, t)
            for k in range(len(smin)):
                if s > smin[k]: o[k] += 2 * y * dl * dx
    return o
if __name__ == "__main__":
    LM = np.arange(2, 7.01, .5); R = []
    for r, ar in A.items():
        for n in F.names(r):
            f = F.field(n); d = f["d"]; c = SkyCoord(f["ra0"], f["de0"], unit="deg").galactic; l, b = c.l.deg, c.b.deg; e = np.hypot(d.pmra_error, d.pmdec_error).values / 2 ** .5; g = pd.cut(d.phot_g_mean_mag, G, labels=False).fillna(4).astype(int).values; D = np.clip(d.D.values, .1, 60); dq = np.digitize(D, [.5, 1, 2, 4, 7, 20])
            cell = pd.DataFrame(dict(g=g, dq=dq, e=e, D=D)).groupby(["g", "dq"]).agg(n=("e", "size"), e=("e", "median"), D=("D", "median")).reset_index()
            for ds, h in cell.groupby("dq"):
                Ds = np.average(h.D, weights=h.n); smin = np.maximum(KS * 1.59 * h.e.values, AUM / h.D.values)
                for lm in LM:
                    x = np.geomspace(.02, .97, 12); dd = x * Ds; dx = np.gradient(dd); acc = np.zeros(len(h)); cuts = np.zeros(len(h))
                    for q, w in zip(dd, dx):
                        tE = np.sqrt(W.G4 * 10 ** lm * (1 / q - 1 / Ds)); m = np.hypot(*(rg.normal(0, 155, 2) + 170)) / 4.74 / q; acc += area(tE, m, smin, T) / 206264806. ** 2 * W.halo(l, b, q) / 10 ** lm * q ** 2 * w * 1e9
                    for gi, nn, v in zip(h.g, h.n, acc): R.append((r, lm, gi, nn * v * ar / PIX / 20))
        print(r, flush=True)
    R = pd.DataFrame(R, columns="region lm g N".split()); print(f"expected stars for f = 1 (k = {KS}, {AUM} AU)"); t = R.pivot_table(index="lm", columns="region", values="N", aggfunc="sum"); t["all"] = t.sum(axis=1); t["f95"] = 3 / t["all"]; print(t.round(3).to_string()); t = R.pivot_table(index="lm", columns="g", values="N", aggfunc="sum"); t.columns = ["G<16", "16-18", "18-19", "19-20", ">20"]; print(t.round(2).to_string())
