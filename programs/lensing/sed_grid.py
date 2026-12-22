"""Synthetic photometry grid: Castelli and Kurucz (2004) models (STScI ck04models) through SVO filter curves, with extinction (Fitzpatrick 1999, R_V 3.1). Output data/sed/grid.npz: surface flux through each band [erg/s/cm2/A for a stellar surface] for Teff, logg, [M/H], E(B-V)."""
import os, io, requests, numpy as np; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
O = "data/sed"; B = "https://archive.stsci.edu/hlsps/reference-atlases/cdbs/grid/ck04models/"; os.makedirs(O + "/ck04", exist_ok=True); os.makedirs(O + "/filters", exist_ok=True)
BANDS = ["SkyMapper/SkyMapper.u", "SkyMapper/SkyMapper.v", "SkyMapper/SkyMapper.g", "SkyMapper/SkyMapper.r", "SkyMapper/SkyMapper.i", "SkyMapper/SkyMapper.z", "PAN-STARRS/PS1.g", "PAN-STARRS/PS1.r", "PAN-STARRS/PS1.i", "PAN-STARRS/PS1.z", "PAN-STARRS/PS1.y", "2MASS/2MASS.J", "2MASS/2MASS.H", "2MASS/2MASS.Ks", "WISE/WISE.W1", "WISE/WISE.W2", "GAIA/GAIA3.G", "GAIA/GAIA3.Gbp", "GAIA/GAIA3.Grp"]
TE = [*range(3500, 13000, 250), *range(13000, 20001, 1000)]; ZM = ["m20", "m15", "m10", "m05", "p00"]; LG = [2., 2.5, 3., 3.5, 4., 4.5, 5.]; EB = np.arange(0, .61, .05)
def dl(u, p):
    if not os.path.exists(p):
        r = requests.get(u, timeout=120); r.raise_for_status(); open(p, "wb").write(r.content)
for b in BANDS: dl(f"https://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id={b}", f"{O}/filters/{b.split('/')[1]}.dat")
def f99(lam):   # A(lam)/E(B-V), Fitzpatrick 1999 spline, R_V 3.1
    from scipy.interpolate import CubicSpline
    x = np.array([0, .377, .820, 1.667, 1.828, 2.141, 2.433, 3.704, 3.846]); k = np.array([0, .265, .829, 2.688, 3.055, 3.806, 4.315, 6.265, 6.591]); return np.interp(1e4 / lam, [0, 99], [0, 0]) + CubicSpline(x, k)(np.clip(1e4 / lam, 0, 3.846))
if __name__ == "__main__":
    J = [(f"{B}ck{z}/ck{z}_{t}.fits", f"{O}/ck04/ck{z}_{t}.fits") for z in ZM for t in TE]
    def tryd(j):
        try: dl(*j)
        except Exception as e: print(j[0], repr(e)[:80])
    with ThreadPoolExecutor(4) as ex: list(ex.map(tryd, J))
    F = [np.loadtxt(f"{O}/filters/{b.split('/')[1]}.dat").T for b in BANDS]; G = np.full((len(ZM), len(TE), len(LG), len(EB), len(BANDS)), np.nan)
    for a, z in enumerate(ZM):
        for b, t in enumerate(TE):
            p = f"{O}/ck04/ck{z}_{t}.fits"
            if not os.path.exists(p): continue
            d = fits.getdata(p); w = np.asarray(d["WAVELENGTH"], float)
            for c, g in enumerate(LG):
                f = np.asarray(d["g%02d" % round(10 * g)], float)
                if f.max() <= 0: continue
                for j, (x, T) in enumerate(F):
                    q = np.unique(np.r_[x, w[(w > x[0]) & (w < x[-1])]]); y = np.interp(q, w, f); R = np.interp(q, x, T); e = 10 ** (-.4 * np.outer(EB, f99(q)))
                    G[a, b, c, :, j] = np.trapezoid(y * e * R * q, q, axis=1) / np.trapezoid(R * q, q)
    piv = np.array([np.sqrt(np.trapezoid(T * x, x) / np.trapezoid(T / x, x)) for x, T in F]); np.savez(O + "/grid.npz", G=G, TE=TE, LG=LG, EB=EB, Z=[-2., -1.5, -1., -.5, 0.], bands=[b.split("/")[1] for b in BANDS], pivot=piv); print("grid", np.isfinite(G[..., 0, 0]).sum(), "models"); print(dict(zip([b.split('/')[1] for b in BANDS], piv.round(0))))
