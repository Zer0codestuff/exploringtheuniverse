"""Reduce Gaia DR4 mean RVS spectra (961 points, 846 to 870 nm) to 52 numbers: least-squares fit of 40 stellar patterns and 12 smooth terms, with outliers clipped."""
import numpy as np
from numba import njit
NB = 961

@njit
def _prep(f, e, n, ncomb, ok, med, w, x, sn, err):
    """Valid bins, median flux, weights 1/max(e, local median e)^2, median S/N."""
    ns, nb = f.shape; nk = 31
    buf = np.empty(nb, np.float32); bm = np.empty(nk, np.float32); b2 = np.empty(31, np.float32)
    for i in range(ns):
        nmin = max(6, ncomb[i] // 2); c = 0
        for j in range(nb):
            o = np.isfinite(f[i, j]) and np.isfinite(e[i, j]) and e[i, j] > 0 and n[i, j] >= nmin
            ok[i, j] = o
            if o:
                buf[c] = f[i, j]; c += 1
        if c < 200:
            med[i] = 0; sn[i] = 0; err[i] = 0; ok[i, :] = False; w[i, :] = 0; x[i, :] = 0
            continue
        med[i] = np.median(buf[:c])
        for b in range(nk):
            c = 0
            for j in range(b * 31, b * 31 + 31):
                if ok[i, j]:
                    b2[c] = e[i, j]; c += 1
            bm[b] = np.median(b2[:c]) if c > 10 else np.nan
        ge = np.nanmedian(bm); sn[i] = med[i] / ge; err[i] = ge
        for b in range(nk):
            if not np.isfinite(bm[b]):
                bm[b] = ge
        for j in range(nb):
            u = (j - 15.0) / 31.0
            b = int(min(max(np.floor(u), 0), nk - 2)); u = min(max(u - b, 0.0), 1.0)
            le = bm[b] * (1 - u) + bm[b + 1] * u
            if ok[i, j]:
                v = max(le, e[i, j]); w[i, j] = 1 / (v * v); x[i, j] = f[i, j]
            else:
                w[i, j] = 0; x[i, j] = med[i]

@njit
def _clip(f, m, w, ok, x, clip):
    ns, nb = f.shape; buf = np.empty(nb, np.float32)
    for i in range(ns):
        c = 0
        for j in range(nb):
            if ok[i, j]:
                buf[c] = abs(f[i, j] - m[i, j]); c += 1
        if c == 0:
            continue
        sc = 1.4826 * np.median(buf[:c])
        for j in range(nb):
            if ok[i, j]:
                t = clip * max(sc, 1 / np.sqrt(w[i, j]))
                x[i, j] = f[i, j] if abs(f[i, j] - m[i, j]) < t else m[i, j]
            else:
                x[i, j] = m[i, j]

def residual(f, e, n, ncomb, Q, nit=3, clip=4.0):
    ns = len(f); ok = np.empty(f.shape, np.bool_); med = np.empty(ns, np.float32); sn = np.empty(ns, np.float32); err = np.empty(ns, np.float32)
    w = np.empty_like(f); x = np.empty_like(f)
    _prep(f, e, n, ncomb, ok, med, w, x, sn, err)
    for i in range(nit):
        m = (x @ Q) @ Q.T
        _clip(f, m, w, ok, x, clip)
    c = x @ Q; m = c @ Q.T
    r = np.where(ok, f - m, np.float32(0))
    return r, w, ok, m, c, sn, err

def _dense(col, dtype):
    c = col.combine_chunks()
    v = c.flatten() if hasattr(c, "flatten") else c
    a = v.to_numpy(zero_copy_only=False).astype(dtype, copy=False)
    n = len(c)
    assert len(a) == n * NB, (len(a), n)
    return a.reshape(n, NB)

def nccd(T):
    """Number of CCD spectra per bin. `index` lists the bins that lack some of the `combined_ccds`, `combined_ccd_in_index` their numbers
    (checked: zero exactly where the flux is NaN)."""
    idx = T["index"].combine_chunks(); val = T["combined_ccd_in_index"].combine_chunks()
    L = np.diff(idx.offsets.to_numpy())
    iv = idx.flatten().to_numpy(zero_copy_only=False); vv = val.flatten().to_numpy(zero_copy_only=False)
    out = np.repeat(T["combined_ccds"].to_numpy().astype(np.int16)[:, None], NB, 1)
    ok = iv < NB
    out[np.repeat(np.arange(len(L)), L)[ok], iv[ok]] = vv[ok]
    return out

def P(bp_rp, mh, alphafe):
    """polynomial terms in colour, [M/H] and [alpha/Fe]"""
    a = np.c_[(bp_rp - 1.2) / .25, mh / .25, alphafe / .1].astype(float)
    o = [np.ones(len(a))] + list(a.T) + [a[:, i] * a[:, j] for i in range(3) for j in range(i, 3)] + [a[:, 0] ** i * a[:, 1] ** j for i in range(4) for j in range(4) if 2 < i + j < 5]
    return np.array(o).T

def design(Z, b, m, s):
    """terms of the regression that predicts the absolute magnitude from the 52 numbers and BP-RP"""
    Z = np.clip((Z - m) / s, -6, 6); b = (b - 1.2) / .25; k = Z[:, :14]
    return np.array([np.ones(len(b)), b, b * b, b ** 3, b ** 4] + list(Z.T) + [k[:, i] * b for i in range(14)] + [k[:, i] * k[:, j] for i in range(10) for j in range(i, 10)] + [k[:, i] ** 3 for i in range(8)]).T
