"""FORECAST: how many of the 174,679 quasars of sample S (one Gaia source, G < 20) should be lensed so that two images lie 60 to 200 mas apart?
Isothermal ellipsoids + shear, velocity dispersion function of all galaxies (Bernardi et al. 2010, no evolution) or of early types only (Choi et al. 2007), quasar counts as a broken power law (magnification bias).
Images further than 0.4 arcsec away must be fainter than G 20.7, otherwise Gaia lists them and S drops the quasar. usage: lenscast.py [n shapes]"""
import sys; sys.path.insert(0, "programs/lensing"); import os, numpy as np, pandas as pd, foldmodel as F, multiprocessing as mp; from scipy.special import gamma; from astropy.cosmology import FlatLambdaCDM
C = FlatLambdaCDM(70, .3); SH = "data/lensing/qso/shapes.npz"
def shape(seed):
    R = np.random.default_rng(seed); O = []
    for _ in range(250):
        q = np.clip(R.normal(.75, .16), .3, .99); g = np.exp(R.normal(np.log(.05), .5)); m = (1. * np.sqrt(q), q, 0., g, R.uniform(0, np.pi), 0., 0.); r = 2. * np.sqrt(R.random()); a = R.uniform(0, 6.283); b = (r * np.cos(a), r * np.sin(a))
        m = (1 / np.sqrt(q), *m[1:])      # Einstein radius (area) = b sqrt(q) = 1
        try: I = F.images(*b, m, R=3.4, n=171)
        except Exception: continue
        if len(I) < 2: continue
        mu = np.abs([F.mu(*i, m) for i in I]); I = np.array(I); k = np.argsort(-mu)[:5]; x = np.full((5, 3), np.nan); x[:len(k)] = np.c_[I[k], mu[k]]; O.append(x)
    return np.array(O)
def counts(m, mb=19.1, a=-1.3, b=-3.2):      # quasar number counts per magnitude, slopes of the luminosity function
    return 1 / (10 ** (.4 * (a + 1) * (m - mb)) + 10 ** (.4 * (b + 1) * (m - mb)))
def vdf(s, kind):
    p, s0, a, b = dict(all=(2.099e-2, 113.78, .94, 1.85), early=(8e-3 * .343, 161., 2.32, 2.67))[kind]; return p * (s / s0) ** a * np.exp(-(s / s0) ** b) * b / gamma(a / b)     # per ln(sigma), per Mpc^3 comoving
if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 160
    if not os.path.exists(SH):
        with mp.Pool(2) as p: X = [x for x in p.imap(shape, range(n)) if len(x)]
        np.savez(SH, X=np.concatenate(X), n=n * 250)
    Z = np.load(SH); X, N = Z["X"], int(Z["n"]); print("shapes", N, "with two or more images", len(X), "with four", (np.isfinite(X[:, :, 2]).sum(1) >= 4).sum()); Abox = np.pi * 4.      # source area in units of theta_E^2
    S = pd.read_parquet("data/lensing/qso/S.parquet", columns=["G", "z"]); R = np.random.default_rng(1); M = 400000; zg = np.linspace(.01, 6, 1200); dc = C.comoving_distance(zg).value; i = R.integers(len(S), size=M); zs, G = S.z.values[i].clip(.8, 5.9), S.G.values[i]; Dcs = np.interp(zs, zg, dc)
    x = R.random(M) ** (1 / 3); Dl = x * Dcs; zl = np.interp(Dl, dc, zg); V = 4 / 3 * np.pi * Dcs ** 3; ls = R.uniform(np.log(15), np.log(420), M); sg = np.exp(ls); te = 4 * np.pi * (sg / 299792.458) ** 2 * (1 - x) * 206264.806
    J = X[R.integers(len(X), size=M)]; E, Nn, mu = J[:, :, 0] * te[:, None], J[:, :, 1] * te[:, None], J[:, :, 2]; mu0 = np.nan_to_num(mu)
    base = V * (np.log(420) - np.log(15)) * Abox * te ** 2 / (4 * np.pi * 206264.806 ** 2) * len(X) / N * len(S)     # expected number per draw, before n(sigma) and bias
    d = np.hypot(E[:, :, None] - E[:, None, :], Nn[:, :, None] - Nn[:, None, :]); d[np.isnan(d)] = 9e9; near = d[np.arange(M), 0] < .4; near[:, 0] = True; muc = (mu0 * near).sum(1); far = np.where(near, 0, mu0).max(1); Gfar = G - 2.5 * np.log10(np.maximum(far, 1e-9) / muc); single = Gfar > 20.7
    bias = counts(G + 2.5 * np.log10(muc)) / counts(G); s2 = d[:, 0, 1]; share = mu0[:, 1] / (mu0[:, 0] + mu0[:, 1]); other = far > 0; blend = np.sort(np.where(near, mu0, 0), 1)[:, ::-1][:, 2] > .15 * mu0[:, 0]
    for kind in ("all", "early"):
        w = base * vdf(sg, kind) / M * bias; allL = (w * (single | ~single)).sum(); print(f"\nvelocity function: {kind}; all lensed quasars among these magnitudes and redshifts: {allL:.0f}; seen as one Gaia source: {w[single].sum():.1f}")
        for lo, hi in ((.02, .06), (.06, .1), (.1, .2), (.2, .4)):
            k = single & (s2 > lo) & (s2 < hi) & (share > .2); f = k & other; t = k & ~other; e = lambda q: np.sqrt((w[q] ** 2).sum()); print(f"  A-B {1000 * lo:.0f} to {1000 * hi:.0f} mas, share > 0.2: small lenses {w[t].sum():.2f} +- {e(t):.2f} (median sigma {np.nan if not t.any() else np.exp(np.interp(.5, np.cumsum(w[t][np.argsort(ls[t])]) / w[t].sum(), np.sort(ls[t]))):.0f} km/s), merging pairs of large lenses {w[f].sum():.2f} +- {e(f):.2f}")
        k = single & (s2 > .06) & (s2 < .2) & (share > .2); print("  Einstein radii of the 60 to 200 mas pairs (16, 50, 84%):", np.interp([.16, .5, .84], np.cumsum(w[k][np.argsort(te[k])]) / w[k].sum(), np.sort(te[k])).round(3), "lens redshift median", np.interp(.5, np.cumsum(w[k][np.argsort(zl[k])]) / w[k].sum(), np.sort(zl[k])).round(2))
