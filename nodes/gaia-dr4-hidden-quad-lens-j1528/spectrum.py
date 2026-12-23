"""Redshift of a galaxy blended with a quasar: DESI DR1 spectrum by range requests, quasar templates + smooth terms + one galaxy archetype (templates: github.com/desihub/redrock-templates)."""
import os, io, requests, warnings; warnings.simplefilter("ignore"); import numpy as np, pandas as pd; from astropy.io import fits; from scipy.cluster.vq import kmeans2
HERE = os.path.dirname(os.path.abspath(__file__)); T = HERE + "/cache/"; os.makedirs(T, exist_ok=True)
for f_ in ("rrtemplate-GALAXY-None-v2.6.fits", "rrtemplate-QSO-HIZ-v1.1.fits"):
    if not os.path.exists(T + f_): r_ = requests.get("https://raw.githubusercontent.com/desihub/redrock-templates/main/" + f_, timeout=200); r_.raise_for_status(); open(T + f_, "wb").write(r_.content)
class Http(io.RawIOBase):
    def __init__(s, url, block=1 << 18):
        s.u, s.b, s.p, s.c = url, block, 0, {}
        s.s = requests.Session()
        s.n = int(s.s.head(url, timeout=60, allow_redirects=True).headers["Content-Length"])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0):
        s.p = o if w == 0 else s.p + o if w == 1 else s.n + o
        return s.p
    def get(s, a, b):
        for k in range(4):
            try:
                r = s.s.get(s.u, headers={"Range": f"bytes={a}-{b-1}"}, timeout=120)
                if r.status_code == 206 and len(r.content) == b - a: return r.content
            except requests.RequestException: pass
        raise IOError("range failed")
    def read(s, n=-1):
        if n < 0: n = s.n - s.p
        n = min(n, s.n - s.p)
        if n <= 0: return b""
        if n > s.b: d = s.get(s.p, s.p + n)
        else:
            i = s.p // s.b; o = s.p % s.b
            if i not in s.c: s.c[i] = s.get(i * s.b, min(s.n, (i + 1) * s.b))
            d = s.c[i][o:o + n]
            if len(d) < n: s.p += len(d); return d + s.read(n - len(d))
        s.p += n
        return d

def spectrum(survey, program, hp, tid):
    u = (f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/{survey}/{program}/{hp//100}/{hp}/"
         f"coadd-{survey}-{program}-{hp}.fits")
    f = Http(u); h = fits.open(f, memmap=False, lazy_load_hdus=True)
    m = h["FIBERMAP"].data; i = np.flatnonzero(m["TARGETID"] == tid)[0]
    info = {k: m[k][i] for k in ("TARGET_RA", "TARGET_DEC", "COADD_EXPTIME", "COADD_NUMEXP", "FLUX_G", "FLUX_R", "FLUX_Z") if k in m.names}
    out = []
    for b in "BRZ":
        w = h[b + "_WAVELENGTH"].data.astype(float)
        out.append(pd.DataFrame(dict(arm=b, wave=w, flux=np.asarray(h[b + "_FLUX"].section[i:i + 1]).ravel().astype(float),
                                     ivar=np.asarray(h[b + "_IVAR"].section[i:i + 1]).ravel().astype(float))))
    return pd.concat(out), info

SMOOTH = 16
def load(low=False):
    h = fits.open(T + ("rrtemplate-QSO-LOZ-v1.0.fits" if low else "rrtemplate-QSO-HIZ-v1.1.fits"))[0]; Q = h.data; lq = 10 ** (h.header["CRVAL1"] + h.header["CDELT1"] * np.arange(Q.shape[1]))
    g = fits.open(T + "rrtemplate-GALAXY-None-v2.6.fits"); B = g[0].data; lg = g[0].header["CRVAL1"] + g[0].header["CDELT1"] * np.arange(B.shape[1])
    C = g[1].data[::4]; o = (lg > 3000) & (lg < 7000); S = C @ B[:, o][:, ::60]; C = C[S.mean(1) > 0]; S = S[S.mean(1) > 0]; S = S / S.mean(1)[:, None]
    c, l = kmeans2(np.clip(S, 0, 5), 40, seed=1, minit="++"); C = C / (C @ B[:, o].mean(1))[:, None]; A = np.array([C[l == j].mean(0) for j in range(40) if (l == j).any()]) @ B
    k = 15; n = B.shape[1] // k * k   # 1.5 A rest-frame bins
    return lq, Q, lg[:n].reshape(-1, k).mean(1), A[:, :n].reshape(len(A), -1, k).mean(2)
def rebin(d, n=3):
    o = []
    for b in "BRZ":
        q = d[d.arm == b]; m = len(q) // n * n; iv = q.ivar.values[:m].reshape(-1, n); s = iv.sum(1)
        o.append(np.c_[q.wave.values[:m].reshape(-1, n).mean(1), (q.flux.values[:m].reshape(-1, n) * iv).sum(1) / s.clip(1e-12), s])
    o = np.concatenate(o); o = o[o[:, 2] > 0]; return o.T
Zg = np.arange(.05, 1.3, .0003)
def scan(d, zq, tpl, zs=Zg, lya=True):
    lq, Q, lg, A = tpl; w, y, iv = rebin(d); r = w / (1 + zq)
    ok = (r > (1230 if lya else 0)) & (r < lq[-1]) & (np.abs(r - 1545) > 25 * 0)   # redward of Lyman alpha
    w, y, iv, r = w[ok], y[ok], iv[ok], r[ok]; s = np.sqrt(iv); x = (w - w.mean()) / np.ptp(w)
    M = np.array([np.interp(r, lq, q) * p for q in Q for p in (1, x)]).T
    if SMOOTH: M = np.c_[M, np.polynomial.legendre.legvander(2 * (w - w[0]) / np.ptp(w) - 1, SMOOTH)]   # only features narrower than about 300 A count
    U, sv, _ = np.linalg.svd(M * s[:, None], full_matrices=False); U = U[:, sv > sv[0] * 1e-9]
    Y = y * s; Y0 = Y - U @ (U.T @ Y); c0 = Y0 @ Y0
    # one round of clipping narrow absorption against the quasar-only fit would hide galaxy lines: not done
    D = np.zeros((len(zs), len(A)))
    for i, z in enumerate(zs):
        g = np.array([np.interp(w / (1 + z), lg, a) for a in A]) * s; g -= (g @ U) @ U.T
        n = (g * g).sum(1); D[i] = np.where(g @ Y0 > 0, (g @ Y0) ** 2 / n.clip(1e-12), 0)
    return c0, len(Y) - U.shape[1], D
def best(D, zs=Zg):
    m = D.max(1); i = m.argmax(); far = np.abs(zs - zs[i]) > .01
    j = np.where(far, m, 0).argmax(); return zs[i], m[i], zs[j], m[j]
