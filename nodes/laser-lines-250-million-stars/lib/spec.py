"""Reader of the Gaia DR4 mean RVS spectra and narrow line statistic for combined RVS spectra.

residual = flux - projection on (40 stellar components + 12 smooth terms), outliers replaced by the model and refitted.
S_w = sum(g r / e^2) / sqrt(sum(g^2 / e^2)) for Gaussian lines of FWHM w bins; e = max(published scatter error, local median error).
S is divided by max(1, robust scatter of S in the same spectrum).
A bin counts only if at least half of the combined CCD spectra (and at least 6) contribute.
"""
import numpy as np
from numba import njit
from scipy.special import erf
import io, pyarrow.parquet as pq
WID = (1.0, 3.0, 5.0, 8.0, 14.0)                       # FWHM in bins of 0.025 nm; the instrument has 3.0
NB = 961

def kern(w):
    if w <= 1.0:
        return np.array([1.0], np.float32)
    s = w / 2.3548; h = int(np.ceil(2.5 * s)); x = np.arange(-h, h + 1)
    k = 0.5 * (erf((x + .5) / s / 2 ** .5) - erf((x - .5) / s / 2 ** .5))
    return (k / k.max()).astype(np.float32)
K = [kern(w) for w in WID]
KH = np.array([len(k) // 2 for k in K]); KM = np.zeros((len(K), 2 * KH.max() + 1), np.float32)
for _i, _k in enumerate(K):
    KM[_i, :len(_k)] = _k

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

@njit(fastmath=True)
def _acc(o, a, v):
    for j in range(len(o)):
        o[j] += a * v[j]

@njit(fastmath=True)
def _stat(r, w, KM, KH, KW, S, mad):
    ns, nb = r.shape; nk = len(KH); P = KH.max(); z = nb + 2 * P
    num = np.empty(nb, np.float32); den = np.empty(nb, np.float32); fr = np.empty(nb, np.float32); buf = np.empty(nb, np.float32)
    rw = np.zeros(z, np.float32); g = np.zeros(z, np.float32); ww = np.zeros(z, np.float32)
    for i in range(ns):
        for j in range(nb):
            rw[P + j] = r[i, j] * w[i, j]; g[P + j] = np.float32(1) if w[i, j] > 0 else np.float32(0); ww[P + j] = w[i, j]
        for k in range(nk):
            h = KH[k]
            num[:] = 0; den[:] = 0; fr[:] = 0
            for q in range(-h, h + 1):
                a = KM[k, q + h]; a2 = np.float32(a * a); o = P + q
                _acc(num, a, rw[o:o + nb]); _acc(den, a2, ww[o:o + nb]); _acc(fr, a2, g[o:o + nb])
            lim = np.float32(0.8 * KW[k]); s = S[k, i]
            for j in range(nb):
                s[j] = num[j] / np.sqrt(den[j]) if fr[j] > lim else np.float32(0)
                buf[j] = abs(s[j])
            mm = np.float32(1.4826) * np.median(buf[::2]); mad[k, i] = mm
            if mm > 1:
                for j in range(nb):
                    s[j] /= mm

def stat(r, w):
    """S for each width: array nwidth x nstar x NB, and robust scatter of the raw S."""
    S = np.empty((len(K),) + r.shape, np.float32); mad = np.empty((len(K), len(r)), np.float32)
    _stat(r, w, KM, KH, np.array([(k * k).sum() for k in K]), S, mad)
    return S, mad

@njit
def summary(r, w, ok, S, ndof):
    """Per star: reduced chi square, strongest peak and dip over all widths (value, bin, width index)."""
    nk, ns, nb = S.shape; chi = np.zeros(ns, np.float32); pk = np.zeros((ns, 6), np.float32)
    for i in range(ns):
        c = 0.0; m = 0
        for j in range(nb):
            if ok[i, j]:
                c += r[i, j] ** 2 * w[i, j]; m += 1
        chi[i] = c / max(m - ndof, 1)
        for k in range(nk):
            for j in range(nb):
                s = S[k, i, j]
                if s > pk[i, 0]:
                    pk[i, 0] = s; pk[i, 1] = j; pk[i, 2] = k
                elif s < pk[i, 3]:
                    pk[i, 3] = s; pk[i, 4] = j; pk[i, 5] = k
    return chi, pk

@njit
def _peaks(S, thr, sep, sign, out, mx):
    """Local extrema of sign*S over width and wavelength: a bin whose best width value is the largest within +-sep bins."""
    nk, ns, nb = S.shape; b = np.empty(nb, np.float32); q = np.empty(nb, np.int64); c = 0
    for i in range(ns):
        hit = False
        for j in range(nb):
            b[j] = -1e9
            for k in range(nk):
                v = sign * S[k, i, j]
                if v > b[j]:
                    b[j] = v; q[j] = k
            if b[j] >= thr:
                hit = True
        if not hit:
            continue
        for j in range(nb):
            if b[j] < thr:
                continue
            best = True
            for l in range(max(0, j - sep), min(nb, j + sep + 1)):
                if b[l] > b[j] or (b[l] == b[j] and l < j):
                    best = False; break
            if best and c < mx:
                out[c, 0] = i; out[c, 1] = j; out[c, 2] = q[j]; c += 1
    return c

def peaks(S, thr, sign, sep=8, mx=2000000):
    out = np.empty((mx, 3), np.int32); c = _peaks(S, thr, sep, sign, out, mx)
    return out[:c]

def _dense(col, dtype):
    c = col.combine_chunks()
    v = c.flatten() if hasattr(c, "flatten") else c
    a = v.to_numpy(zero_copy_only=False).astype(dtype, copy=False)
    n = len(c)
    assert len(a) == n * NB, (len(a), n)
    return a.reshape(n, NB)

def groups(buf, chunk=5000):
    """Yield (meta DataFrame, flux, err, nccd) in chunks of spectra."""
    p = pq.ParquetFile(io.BytesIO(buf) if isinstance(buf, bytes) else buf)
    for g in range(p.metadata.num_row_groups):
        T = p.read_row_group(g)
        f = _dense(T["flux"], np.float32); e = _dense(T["flux_error"], np.float32); n = nccd(T)
        m = T.select(["source_id", "combined_transits", "combined_ccds", "deblended_ccds", "normalisation_method", "combination_method",
                      "is_contaminated", "has_spikes", "invalid_radial_velocity"]).to_pandas()
        del T
        for a in range(0, len(m), chunk):
            yield m.iloc[a:a + chunk].reset_index(drop=True), f[a:a + chunk], e[a:a + chunk], n[a:a + chunk]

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
