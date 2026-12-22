"""Host mass of HD 15249 from two isochrone grids (MIST 1.2, Dartmouth 2008): parallax from the orbit fit, B V J H Ks (plus Gaia bands for MIST), spectroscopic Teff and [M/H]. Then the dark-companion mass and P(> limit)."""
import sys, glob, re, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
from tiorb import m2dark
G = "data/dynamics/iso_grid/"; PLX, EPLX = 13.29, .01; DM = -5 * np.log10(PLX / 100); COLS = ["age", "m", "teff", "B", "V", "J", "H", "Ks", "G", "BP", "RP"]
OUT = "data/dynamics/hd15249_m1.npz"
OBS = dict(V=(9.08, .02), BV=(.565, .02), J=(7.978, .03), H=(7.706, .03), Ks=(7.661, .033), G=(8.950, .02), BPRP=(.7347, .02)); EXT = dict(B=4.1, V=3.1, J=.87, H=.56, Ks=.35, G=2.7, BP=3.3, RP=1.9)
TEFF = (6040., 100.); MH = (-.25, .13)  # DR4: Teff 5942, 5972, 6105, 6225; [M/H] -0.10, -0.21, -0.33, -0.41, FLAME -0.18


def mist():
    O = {}
    for f in glob.glob(G + "mist/*/*.cmd"):
        z = float(re.search(r"feh_([mp])(\d\.\d\d)", f).expand(r"\1\2").replace("m", "-").replace("p", "")); d = pd.read_csv(f, sep=r"\s+", comment="#", header=None); d = d[(d[33] <= 2) & (d[33] >= 0) & (d[2] > .7) & (d[2] < 1.4)]; O[z] = pd.DataFrame(dict(age=10 ** (d[1] - 9), m=d[3], mi=d[2], teff=10 ** d[4], B=d[10], V=d[11], J=d[14], H=d[15], Ks=d[16], G=d[30], BP=d[31], RP=d[32])).query("age<=13.6 and age>.1"); O[z].attrs["mh"] = z + .03
    return O


def dsep():
    O = {}
    for z, k in ((-1., "m10"), (-.5, "m05"), (0., "p00"), (.2, "p02")):
        R = []
        for s in ("", "_2"):
            for f in glob.glob(G + f"dsep/isochrones/UBVRIJHKsKp/feh{k}afep0.UBVRIJHKsKp{s}"):
                a = None
                for l in open(f):
                    if l.startswith("#AGE"): a = float(re.search(r"AGE=\s*([\d.]+)", l).group(1))
                    elif l[0] != "#" and l.strip(): R.append([a] + [float(x) for x in l.split()])
        d = pd.DataFrame(R); d = d[(d[2] > .7) & (d[2] < 1.4) & (d[4] > 3.8)]; O[z] = pd.DataFrame(dict(age=d[0], m=d[2], mi=d[2], teff=10 ** d[3], B=d[7], V=d[8], J=d[11], H=d[12], Ks=d[13], G=np.nan, BP=np.nan, RP=np.nan))
    return O


def grid(O, dm=.0025):
    M = np.arange(.75, 1.3, dm); C = ["m", "teff", "B", "V", "J", "H", "Ks", "G", "BP", "RP"]; ages = np.arange(.5, 13.6, .25); Z = sorted(O); T = np.full((len(Z), len(ages), len(M), len(C)), np.nan)
    for i, z in enumerate(Z):
        A = sorted(O[z].age.unique()); U = np.full((len(A), len(M), len(C)), np.nan)
        for j, a in enumerate(A): g = O[z][O[z].age == a].sort_values("mi"); U[j] = np.array([np.interp(M, g.mi, g[c], left=np.nan, right=np.nan) for c in C]).T
        for j, a in enumerate(ages):
            k = np.clip(np.searchsorted(A, a), 1, len(A) - 1); w = (a - A[k - 1]) / (A[k] - A[k - 1])
            if -1e-6 <= w <= 1.0001: T[i, j] = U[k - 1] * (1 - w) + U[k] * w
    return np.array(Z), ages, M, T


def post(g, mh=MH, teff=TEFF, amin=0., bands=None, n=20000, seed=0):
    Z, ages, M, T = g; rng = np.random.default_rng(seed); zz = np.arange(-.75, .15, .05); L, V = [], []; bands = bands or list(OBS)
    for z in zz:
        k = np.clip(np.searchsorted(Z, z), 1, len(Z) - 1); w = (z - Z[k - 1]) / (Z[k] - Z[k - 1]); X = T[k - 1] * (1 - w) + T[k] * w
        for eb in (0., .01, .02, .03):
            c = dict(zip(["m", "teff", "B", "V", "J", "H", "Ks", "G", "BP", "RP"], np.moveaxis(X, -1, 0))); p = {q: c[q] + DM + EXT[q] * eb for q in EXT}; p["BV"] = p["B"] - p["V"]; p["BPRP"] = p["BP"] - p["RP"]; x = ((c["teff"] - teff[0]) / teff[1]) ** 2 + ((z - mh[0]) / mh[1]) ** 2
            for b in bands:
                if np.isfinite(p[b]).any(): x = x + ((p[b] - OBS[b][0]) / OBS[b][1]) ** 2
            x = np.where(ages[:, None] < amin, np.nan, x); L.append(-.5 * x - 2.35 * np.log(M)); V.append(np.stack([c["m"], np.broadcast_to(ages[:, None], x.shape), np.full(x.shape, z), c["teff"]], -1))
    L = np.concatenate([l.ravel() for l in L]); V = np.concatenate([v.reshape(-1, 4) for v in V]); ok = np.isfinite(L); L, V = L[ok], V[ok]; p = np.exp(L - L.max()); return V[rng.choice(len(L), n, p=p / p.sum())], -2 * L.max()


def kin(a, U=14.25, V=-73.97, W=-62.09):
    """probability of the space motion (LSR, km/s) for age a [Gyr]: thin disc with dispersions growing as age^0.35 (94%), thick disc of 10 +/- 1.5 Gyr (6%)"""
    k = (np.maximum(a, .3) / 5) ** .35; s = np.array([36, 21, 18])[:, None] * k; t = (67, 38, 35); n = 1 / np.prod(s, 0) * np.exp(-U ** 2 / 2 / s[0] ** 2 - (V + s[0] ** 2 / 80) ** 2 / 2 / s[1] ** 2 - W ** 2 / 2 / s[2] ** 2); T = 1 / np.prod(t) * np.exp(-U ** 2 / 2 / t[0] ** 2 - (V + 46) ** 2 / 2 / t[1] ** 2 - W ** 2 / 2 / t[2] ** 2)
    return .94 * n / 13 + .06 * T * np.exp(-(a - 10) ** 2 / 4.5) / (1.5 * 2.507)


def summary(m1, A, seed=1):
    rng = np.random.default_rng(seed); i = rng.integers(len(A), size=4000); j = rng.integers(len(m1), size=4000); m = np.array([m2dark(a, x) for a, x in zip(A[i], m1[j])]); return m


if __name__ == "__main__":
    f = lambda x: "%.3f [%.3f, %.3f]" % tuple(np.percentile(x, [50, 2.5, 97.5])); g = {"MIST": grid(mist()), "Dartmouth": grid(dsep())}; S = {}
    for n in g:
        for lab, k in (("base", {}), ("age > 8 Gyr", dict(amin=8.)), ("[M/H] -0.41 +/- 0.05", dict(mh=(-.41, .05))), ("[M/H] -0.10 +/- 0.05", dict(mh=(-.10, .05))), ("no spectroscopic Teff", dict(teff=(6040., 1e4))), ("only V, B-V, Ks", dict(bands=["V", "BV", "Ks"]))):
            v, c = post(g[n], **k); S[n, lab] = v; print(f"{n:10s} {lab:24s} M1 {f(v[:, 0])} age {f(v[:, 1])} [M/H] {f(v[:, 2])} Teff {np.median(v[:, 3]):.0f} chi2min {c:.1f}")
    rng = np.random.default_rng(3); K = {}
    for n in g: v = post(g[n], n=60000)[0]; w = kin(v[:, 1]); v = v[rng.choice(len(v), 20000, p=w / w.sum())]; K[n] = v[:, 0]; print(f"{n:10s} with the space motion      M1 {f(v[:, 0])} age {f(v[:, 1])} [M/H] {f(v[:, 2])}")
    b, k_ = np.concatenate([S[n, "base"][:, 0] for n in g]), np.concatenate(list(K.values())); np.savez(OUT, base=b.astype("f4"), kin=k_.astype("f4")); print("both grids: photometry and spectra", f(b), "| with space motion", f(k_))
    for k in sys.argv[1:]:
        H = np.load(f"data/dynamics/hd15249_{k}.npz")["H"]; A = H[:, 3] / H[:, 11] / np.exp(H[:, 0]) ** (2 / 3)
        for l, m1 in (("photometry, spectra", b), ("with space motion", k_)): m = summary(m1, A); print(f"{k:18s} {l:20s} dark M2 {f(m)}", *("P(>%.2f) %.2f" % (x, (m > x).mean()) for x in (1.35, 1.37, 1.38, 1.40)))
