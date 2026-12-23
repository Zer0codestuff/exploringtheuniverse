"""Redshift of a galaxy hidden in (or blended with) a quasar spectrum: quasar templates at the known redshift times a
straight line, plus one of 40 galaxy archetypes with positive amplitude, over 0.05 < z < 1.3.
usage: twofit.py <spectrum.csv> <zq> | twofit.py null (other DESI quasars of the same file, same search)"""
import sys, numpy as np, pandas as pd
from astropy.io import fits
from scipy.cluster.vq import kmeans2
T = "data/lensing/qso/tmpl/"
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
if __name__ == "__main__":
    tpl = load()
    if sys.argv[1] == "known":
        sys.path.insert(0, "programs/lensing"); import desispec, warnings; warnings.simplefilter("ignore"); low = load(True)
        K = pd.read_csv("data/lensing/qso/spec/known_desi.csv"); K = K[K.program.isin(["dark", "bright"]) & (K.survey != "special")]
        for q in K.itertuples():
            try:
                d, _ = desispec.spectrum(q.survey, q.program, q.healpix, q.targetid); c0, n, D = scan(d, q.zq if q.spectype != "QSO" else q.z, low if q.zq < 1.6 else tpl, Zg[::2])
                b = best(D, Zg[::2]); print(q.name, q.program, q.spectype, "zq", q.zq, "known zl", q.zl, "FOUND" if abs(b[0] - q.zl) < .012 else "no", "best z %.4f dchi2 %.0f next %.4f %.0f" % b, "chi2/n", round(c0 / n, 2), flush=True)
            except Exception as e: print(q.name, "error", str(e)[:80], flush=True)
    elif sys.argv[1] == "null":
        sys.path.insert(0, "programs/lensing"); import desispec
        from astropy.io import fits as F
        L = pd.read_csv("data/lensing/qso/spec/nullqso.csv"); L = L[L.zwarn == 0]
        u = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/dark/97/9771/coadd-main-dark-9771.fits"
        h = F.open(desispec.Http(u), memmap=False, lazy_load_hdus=True); t = h["FIBERMAP"].data["TARGETID"]; W = {b: h[b + "_WAVELENGTH"].data.astype(float) for b in "BRZ"}
        for q in L.itertuples():
            i = np.flatnonzero(t == q.targetid)[0]
            d = pd.concat([pd.DataFrame(dict(arm=b, wave=W[b], flux=np.asarray(h[b + "_FLUX"].section[i:i + 1]).ravel().astype(float), ivar=np.asarray(h[b + "_IVAR"].section[i:i + 1]).ravel().astype(float))) for b in "BRZ"])
            c0, n, D = scan(d, q.z, tpl, Zg[::2]); print(q.targetid, round(q.z, 3), "medflux", round(d.flux.median(), 2), "chi2/n", round(c0 / n, 3), "best z %.4f dchi2 %.0f next %.4f %.0f" % best(D, Zg[::2]), flush=True)
    else:
        d = pd.read_csv(sys.argv[1]); zq = float(sys.argv[2]); c0, n, D = scan(d, zq, tpl); print("chi2/n quasar only", c0, n, "best z %.4f dchi2 %.1f; next %.4f %.1f" % best(D))
        m = D.max(1); o = np.argsort(-m)[:5]; print([(round(Zg[k], 4), round(m[k], 1), int(D[k].argmax())) for k in o]); np.save(sys.argv[1][:-4] + "_scan.npy", D)
