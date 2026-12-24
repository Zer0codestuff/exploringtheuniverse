"""Which wavelengths carry the star signal? b per 250 A piece for J0111+1713 in DESI and BOSS"""
import sys; sys.argv = ["x", "none"]; sys.path[:0] = ["nodes/gaia-dr4-quasar-pairs-hubble-check"]; import numpy as np, pandas as pd, io, requests; from astropy.io import fits; from scipy.interpolate import BSpline; import star as D; from vlba import get
def parts(d, rB, kind, v, step=40.):
    d = d[(d.ivar > 0) & d.wave.between(3750, 9200)]
    for a, b in ((5570, 5585), (5885, 5900), (6295, 6305), (6860, 6930), (7160, 7340), (7590, 7700), (8130, 8370), (8940, 9200)): d = d[~d.wave.between(a, b)]
    x, y, w = d.wave.values, d.flux.values, d.ivar.values; B = BSpline.design_matrix(x, np.arange(3700 - 3 * step, 9260 + 3 * step, step), 3).toarray(); B = B[:, B.sum(0) > 0]; I = 1e-9 * np.eye(B.shape[1])
    for _ in range(3): c = np.linalg.solve((B * w[:, None]).T @ B + I, B.T @ (w * y)); r = (y - B @ c) * np.sqrt(w); w = np.where(abs(r) > 5 * max(1.48 * np.median(abs(r)), 1), 0, w)
    M = np.linalg.inv((B * w[:, None]).T @ B + I); h = fits.open(get("", f"star_{kind}.fits"))[0]; T = h.data[0] * np.sign(np.median(h.data[0])); l = h.header["CRVAL1"] + h.header["CDELT1"] * np.arange(len(T)); l = 10 ** l if h.header["CRVAL1"] < 10 else l; T = T / T[(l > 5600) & (l < 7000)].mean() * 10 ** (-.4 * (rB + 48.6)) * 2.998e18 / 6300 ** 2 * 1e17
    t = np.interp(x / (1 + v / 299792.), l, T); p = t - B @ (M @ (B.T @ (w * t))); e = y - B @ c; return x, w * p * e, w * p * p
if __name__ == "__main__":
    de = D.spectrum(19782, 39628196005544736); r = requests.get("https://dr16.sdss.org/sas/dr16/eboss/spectro/redux/v5_13_0/spectra/lite/5139/spec-5139-55866-0518.fits", timeout=90); h = fits.open(io.BytesIO(r.content))[1].data; bo = pd.DataFrame(dict(wave=10 ** h["loglam"].astype(float), flux=h["flux"].astype(float), ivar=h["ivar"].astype(float))); de.to_pickle("data/lensing/qso/star/desi0.pkl"); bo.to_pickle("data/lensing/qso/star/boss0.pkl")
    e = np.array([3750, 3900, 4000, 4150, 4400, 4700, 5000, 5150, 5300, 5570, 6000, 6500, 6650, 7160, 7900, 8480, 8720, 8940]); O = {}
    for n, d in (("DESI", de), ("BOSS", bo)):
        for k in "GK": x, a, b = parts(d, 21.37, k, 375); i = np.digitize(x, e) - 1; A, S = np.bincount(i, a, len(e))[:-1], np.bincount(i, b, len(e))[:-1]; O[n + k], O[n + k + "s"] = A / S, S ** -.5
    print(pd.DataFrame(O, index=[f"{a}-{b}" for a, b in zip(e[:-1], e[1:])]).round(2).to_string())
