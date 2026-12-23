"""Single-visit test of a line at a fixed wavelength in the Gaia DR4 epoch RVS spectra.

Each visit: local continuum = running median (41 bins, core excluded), z(bin) = matched filter in units of the noise of that visit.
Z = sum z / sqrt(N) needs no flux scale. Outputs: Z at the predicted wavelength, both random halves, sum without the two strongest visits,
excess scatter, and the emitter offset (dra, ddec) [mas] that maximises Z when the line shifts by 0.146 km/s per mas along the scan.
"""
import os, sys, numpy as np, pandas as pd
import rvsio as R
sys.path.insert(0, R.ROOT)
from gdr4 import epochs as E
from linefind import K
G3 = K[1].astype(float); H = len(G3) // 2
KMS_MAS = 0.146

def arr(s):
    return E._arr(s) if isinstance(s, str) else np.asarray(s, float)

def visits(sid):
    """Epoch spectra of one star: transit ids, flux and error arrays (barycentric grid), number of CCDs."""
    d = E.fetch([sid], "EPOCH_SPECTRUM_RVS")[int(sid)]
    if not len(d):
        return None
    f = np.stack([arr(x) for x in d.flux]); e = np.stack([arr(x) for x in d.flux_error])
    s = np.sign(np.nanmedian(e, 1))[:, None]; s[s == 0] = 1
    return d.transit_id.values.astype(np.int64), f * s, np.abs(e), d.combined_ccds.values, pd.to_numeric(d.obs_time_rv).values

def zmap(f, e):
    """Matched filter S of every bin of every visit after removal of a local median continuum."""
    n, nb = f.shape; Z = np.full((n, nb), np.nan)
    for i in range(n):
        ok = np.isfinite(f[i]) & np.isfinite(e[i]) & (e[i] > 0)
        if ok.sum() < 200: continue
        g = np.where(ok, f[i], np.nan)
        W = np.lib.stride_tricks.sliding_window_view(np.pad(g, 30, constant_values=np.nan), 61).copy(); W[:, 25:36] = np.nan
        with np.errstate(all="ignore"): c = np.nanmedian(W, 1)
        # smooth the noisy running median
        c = np.where(np.isfinite(c), c, np.nanmedian(g)); c = np.convolve(np.pad(c, 15, mode="edge"), np.ones(31) / 31, "valid")
        w = np.where(ok, 1 / np.where(ok, e[i], 1) ** 2, 0); r = np.where(ok, g - c, 0)
        num = np.convolve(r * w, G3[::-1], "same"); den = np.convolve(w, G3[::-1] ** 2, "same"); fu = np.convolve(ok * 1., G3[::-1] ** 2, "same") / (G3 ** 2).sum()
        z = np.where(fu > .8, num / np.sqrt(np.maximum(den, 1e-30)), np.nan)
        Z[i] = z / max(1, 1.4826 * np.nanmedian(np.abs(z)))
    return Z

def scan_angles(sid, tid):
    a = E.fetch([sid], "EPOCH_ASTROMETRY")[int(sid)]
    if not len(a): return np.full(len(tid), np.nan)
    th = {int(t): np.nanmedian(E._arr(x) if isinstance(x, str) else x) for t, x in zip(a.transit_id, a.scan_pos_angle)}
    return np.radians(np.array([th.get(int(t), np.nan) for t in tid]))

def at(Z, b):
    """Z of visit i at fractional bin b[i]."""
    j = np.clip(np.floor(b).astype(int), 0, R.NB - 2); u = b - j; i = np.arange(len(Z))
    z = Z[i, j] * (1 - u) + Z[i, j + 1] * u
    return np.where((b < 0) | (b > R.NB - 1), np.nan, z)

def comb(z):
    z = z[np.isfinite(z)]
    return z.sum() / np.sqrt(max(len(z), 1))

def test(sid, wbary, scan=False, sgn=1, rng=np.random.default_rng(0)):
    v = visits(sid)
    if v is None: return None
    tid, f, e, nc, t = v; Z = sgn * zmap(f, e); b0 = (wbary - 846) / 0.025
    # best wavelength within +-2 bins
    db = np.arange(-2, 2.01, .5); q = [comb(at(Z, np.full(len(Z), b0 + d))) for d in db]; k = int(np.nanargmax(q)); b = b0 + db[k]
    z = at(Z, np.full(len(Z), b)); g = np.isfinite(z); z = z[g]; o = dict(source_id=sid, wb=846 + .025 * b, nv=len(z), Z=comb(z))
    if len(z) < 4: return o
    h = []
    for _ in range(20):
        p = rng.permutation(len(z)); h.append(min(comb(z[p[::2]]), comb(z[p[1::2]])))
    s = np.sort(z)[::-1]; o.update(half=np.median(h), Zm2=s[2:].sum() / np.sqrt(len(z) - 2), chi2=((z - z.mean()) ** 2).sum() / (len(z) - 1), zmed=np.median(z), zmax=s[0])
    # null: same statistic at all other bins (time and noise the same)
    P = np.nansum(Z, 0) / np.sqrt(np.maximum(np.isfinite(Z).sum(0), 1)); o["Znull"] = 1.4826 * np.nanmedian(np.abs(P - np.nanmedian(P)))
    if scan:
        th = scan_angles(sid, tid); gg = np.isfinite(th) & g if len(g) == len(th) else np.isfinite(th)
        if gg.sum() > 5:
            sc = 846 / .025 / R.CC * KMS_MAS * (846 + .025 * b) / 846         # bins per mas
            best = (-9, 0, 0); M = {}
            for step, half, cen in ((100, 3000, (0, 0)), (20, 200, None), (5, 40, None)):
                if cen is None: cen = best[1:]
                for x in np.arange(-half, half + 1, step):
                    for y in np.arange(-half, half + 1, step):
                        zz = comb(at(Z[gg], b + sc * ((cen[0] + x) * np.sin(th[gg]) + (cen[1] + y) * np.cos(th[gg]))))
                        if zz > best[0]: best = (zz, cen[0] + x, cen[1] + y)
            o.update(Zoff=best[0], dra=best[1], ddec=best[2], Z0=comb(at(Z[gg], np.full(gg.sum(), b))))
    return o

if __name__ == "__main__":
    pd.set_option("display.width", 250)
    d = pd.read_parquet(R.D + "l1.parquet"); d = d[(d.sgn > 0) & (d.sn < 30) & (~d.wl.between(849.9, 850.2)) ].sort_values("S1", ascending=False).drop_duplicates("source_id").head(30)
    E.fetch(d.source_id.values, "EPOCH_SPECTRUM_RVS"); E.fetch(d.source_id.values, "EPOCH_ASTROMETRY")
    o = [dict(test(s, w, True) or {}, wl=l, S1=q) for s, w, l, q in zip(d.source_id, d.wb, d.wl, d.S1)]
    print(pd.DataFrame(o).round(2).to_string())
