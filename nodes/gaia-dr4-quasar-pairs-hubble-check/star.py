"""Is the light of a foreground star in a DESI DR1 quasar spectrum? Quasar = free cubic spline (knots every 40 A), star = DESI redrock G or K template scaled so that b = 1 is a star as bright as point B."""
import io, os, time, requests, numpy as np, pandas as pd; from astropy.io import fits; from scipy.interpolate import BSpline
from vlba import get, HERE
class Http(io.RawIOBase):      # range requests: only the needed rows of a 200 MB file
    def __init__(s, url, block=1 << 18): s.u, s.b, s.p, s.c, s.s = url, block, 0, {}, requests.Session(); s.n = int(s.s.head(url, timeout=100, allow_redirects=True).headers["Content-Length"])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0): s.p = o if w == 0 else s.p + o if w == 1 else s.n + o; return s.p
    def get(s, a, b):
        for k in range(6):
            try:
                r = s.s.get(s.u, headers={"Range": f"bytes={a}-{b-1}"}, timeout=120)
                if r.status_code == 206 and len(r.content) == b - a: return r.content
            except requests.RequestException: time.sleep(3 * 2 ** k)
        raise IOError("range failed")
    def read(s, n=-1):
        n = s.n - s.p if n < 0 else min(n, s.n - s.p)
        if n <= 0: return b""
        if n > s.b: d = s.get(s.p, s.p + n); s.p += n; return d
        i, o = s.p // s.b, s.p % s.b
        if i not in s.c: s.c[i] = s.get(i * s.b, min(s.n, (i + 1) * s.b))
        d = s.c[i][o:o + n]; s.p += len(d); return d + s.read(n - len(d)) if len(d) < n else d
def spectrum(hp, tid):
    h = fits.open(Http(f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/dark/{hp//100}/{hp}/coadd-main-dark-{hp}.fits"), memmap=False, lazy_load_hdus=True); i = int(np.flatnonzero(h["FIBERMAP"].data["TARGETID"] == tid)[0]); q = lambda n: np.asarray(h[n].section[i:i + 1]).ravel().astype(float)
    return pd.concat([pd.DataFrame(dict(wave=h[b + "_WAVELENGTH"].data.astype(float), flux=q(b + "_FLUX"), ivar=q(b + "_IVAR"))) for b in "BRZ"])
def boss(p, m, f):
    r = get(f"https://dr16.sdss.org/sas/dr16/eboss/spectro/redux/v5_13_0/spectra/lite/{p}/spec-{p}-{m}-{f:04d}.fits", f"boss_{p}_{f}.fits"); h = fits.open(r)[1].data; return pd.DataFrame(dict(wave=10 ** h["loglam"].astype(float), flux=h["flux"].astype(float), ivar=h["ivar"].astype(float)))
def test(d, rB, kind, V, step=40., lo=0.):
    """lo: use only wavelengths above lo for the star (the quasar's own O I, Si II and C II lines lie below 4700 A at z = 2.2)"""
    d = d[(d.ivar > 0) & d.wave.between(3750, 9200)]
    for a, b in ((5570, 5585), (5885, 5900), (6295, 6305), (6860, 6930), (7160, 7340), (7590, 7700), (8130, 8370), (8940, 9200)): d = d[~d.wave.between(a, b)]
    x, y, w = d.wave.values, d.flux.values, d.ivar.values; B = BSpline.design_matrix(x, np.arange(3700 - 3 * step, 9260 + 3 * step, step), 3).toarray(); B = B[:, B.sum(0) > 0]; I = 1e-9 * np.eye(B.shape[1])
    for _ in range(3): c = np.linalg.solve((B * w[:, None]).T @ B + I, B.T @ (w * y)); r = (y - B @ c) * np.sqrt(w); w = np.where(abs(r) > 5 * max(1.48 * np.median(abs(r)), 1), 0, w)
    Mi = np.linalg.inv((B * w[:, None]).T @ B + I); h = fits.open(get(f"https://raw.githubusercontent.com/desihub/redrock-templates/main/rrtemplate-STAR-{kind}-v0.1.fits", f"star_{kind}.fits"))[0]; T = h.data[0] * np.sign(np.median(h.data[0])); l = h.header["CRVAL1"] + h.header["CDELT1"] * np.arange(len(T)); l = 10 ** l if h.header["CRVAL1"] < 10 else l; T = T / T[(l > 5600) & (l < 7000)].mean() * 10 ** (-.4 * (rB + 48.6)) * 2.998e18 / 6300 ** 2 * 1e17; O = []
    for v in V: t = np.interp(x / (1 + v / 299792.), l, T); p = t - B @ (Mi @ (B.T @ (w * t))); m = x > lo; n = (p * w * p)[m].sum(); O.append(((p * w * (y - B @ c))[m].sum() / n, n ** -.5))
    return np.array(O)
