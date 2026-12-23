"""One spectrum out of a public DESI DR1 healpix coadd file, by range requests.
usage: desispec.py <survey> <program> <healpix> <targetid> <out.csv>"""
import sys, io, requests, numpy as np, pandas as pd
from astropy.io import fits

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

if __name__ == "__main__":
    d, info = spectrum(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    d.to_csv(sys.argv[5], index=False); print(info, len(d), d.flux.median())
