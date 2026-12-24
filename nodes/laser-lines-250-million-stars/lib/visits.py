"""Single visits (Gaia DR4 DataLink, EPOCH_SPECTRUM_RVS) of the two lines without a natural explanation, the GALAH spectrum of the first star, and figure 2."""
import io, time, zipfile, numpy as np, pandas as pd, requests
import spec as L
G3 = L.K[1].astype(float); LINES = {5266564936456656128: 867.6575, 5355506188702991360: 853.6195}
GALAH = "https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/analysis_products_single/170115/170115003201103/170115003201103_single_fit_spectrum.fits"
arr = lambda s: np.array([np.nan if x.strip().lower() in ("nan", "null", "") else float(x) for x in s.strip().strip("()[]").split(",")])
def get(url, **k):
    for t in range(6):
        try:
            r = requests.post(url, timeout=600, **k) if "data" in k else requests.get(url, timeout=300); r.raise_for_status(); return r.content
        except requests.RequestException as ex: print("retry", repr(ex)[:80]); time.sleep(15)
    raise SystemExit("no answer from " + url)
def visits(sid, ids=False):
    z = zipfile.ZipFile(io.BytesIO(get("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(sid), RETRIEVAL_TYPE="EPOCH_SPECTRUM_RVS", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"))))
    d = pd.concat([pd.read_csv(z.open(n), low_memory=False) for n in z.namelist() if n.endswith(".csv")]); d = d[d.source_id == sid].sort_values("obs_time_rv")
    f = np.stack([arr(x) for x in d.flux]); e = np.stack([arr(x) for x in d.flux_error]); s = np.sign(np.nanmedian(e, 1))[:, None]; s[s == 0] = 1; return (f * s, np.abs(e), d.transit_id.values.astype(np.int64)) if ids else (f * s, np.abs(e))
def zmap(f, e):
    """matched filter of every bin of every visit, after a running median continuum"""
    Z = np.full(f.shape, np.nan)
    for i in range(len(f)):
        ok = np.isfinite(f[i]) & np.isfinite(e[i]) & (e[i] > 0)
        if ok.sum() < 200: continue
        g = np.where(ok, f[i], np.nan); W = np.lib.stride_tricks.sliding_window_view(np.pad(g, 30, constant_values=np.nan), 61).copy(); W[:, 25:36] = np.nan
        with np.errstate(all="ignore"): c = np.nanmedian(W, 1)
        c = np.where(np.isfinite(c), c, np.nanmedian(g)); c = np.convolve(np.pad(c, 15, mode="edge"), np.ones(31) / 31, "valid"); w = np.where(ok, 1 / np.where(ok, e[i], 1) ** 2, 0); r = np.where(ok, g - c, 0)
        num = np.convolve(r * w, G3[::-1], "same"); den = np.convolve(w, G3[::-1] ** 2, "same"); fu = np.convolve(ok * 1., G3[::-1] ** 2, "same") / (G3 ** 2).sum(); z = np.where(fu > .8, num / np.sqrt(np.maximum(den, 1e-30)), np.nan); Z[i] = z / max(1, 1.4826 * np.nanmedian(np.abs(z)))
    return Z
comb = lambda z: z.sum() / np.sqrt(max(len(z), 1))
def steady(sid):
    f, e = visits(sid); Z = zmap(f, e); b = (LINES[sid] - 846) / .025; j = int(b); z = Z[:, j] * (1 - b + j) + Z[:, j + 1] * (b - j); n = len(z) // 2; early, late = [comb(x[np.isfinite(x)]) for x in (z[:n], z[n:])]; z = z[np.isfinite(z)]; rng = np.random.default_rng(0); h = []
    for _ in range(200): p = rng.permutation(len(z)); h.append(min(comb(z[p[::2]]), comb(z[p[1::2]])))
    return dict(source_id=sid, visits=len(z), all_visits=comb(z), weaker_random_half=np.median(h), early=early, late=late)
def detectors(sid):
    """strength of the line in % of the star's light (peak, instrument width 0.075 nm) for each telescope and each row of detectors, both read from transit_id. The idea and the first measurement are from the cross-check of this node."""
    f, e, t = visits(sid, True); x0 = LINES[sid]; wl = 846 + .025 * np.arange(f.shape[1]); q = np.abs(wl - x0) < .6; g = np.exp(-.5 * ((wl[q] - x0) / (.075 / 2.3548)) ** 2); a = []
    for i in range(len(f)):
        y, s = f[i][q], e[i][q]; k = np.isfinite(y) & np.isfinite(s) & (s > 0)
        if k.sum() < 30: a.append((np.nan, np.nan)); continue
        c = np.nanmedian(f[i]); M = np.c_[g[k], np.ones(k.sum()), (wl[q][k] - x0)] / s[k][:, None]; C = np.linalg.inv(M.T @ M); b = C @ (M.T @ (y[k] / s[k])); a.append((100 * b[0] / c, 100 * C[0, 0] ** .5 / c))
    d = pd.DataFrame(a, columns=["a", "e"]); d["telescope"] = (t >> 15) & 3; d["row"] = (t >> 12) & 7; d = d.dropna(); o = []
    for n in ("telescope", "row"):
        for v, k in d.groupby(n): w = 1 / k.e ** 2; o.append((n, int(v), len(k), (k.a * w).sum() / w.sum(), w.sum() ** -.5))
    w = 1 / d.e ** 2; m = (d.a * w).sum() / w.sum(); return pd.DataFrame(o, columns=["part", "number", "visits", "strength", "error"]), m, w.sum() ** -.5, (((d.a - m) / d.e) ** 2).sum() / (len(d) - 1), (d.a > 0).mean()
def galah():
    """height of a line at the place of [O III] 500.82 nm if the unexplained line were H-alpha, in units of the star's light, and scatter of the same measurement around it"""
    from astropy.io import fits
    t = fits.open(io.BytesIO(get(GALAH)))[1].data; wl, r = np.asarray(t["wave"], float), np.asarray(t["sob"], float) - np.asarray(t["smod"], float); v = LINES[5266564936456656128] / 656.46 * 500.82; s = 1e3 / v
    x = v * 10 / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s * s) + 1.5998e-4 / (38.9 - s * s)) / (1 + 136.95 / 299792.458); grid = np.arange(x - 20, x + 20, .1)
    def fit(a): q = np.abs(wl - a) < 1; g = np.exp(-.5 * ((wl[q] - a) / .25) ** 2); return (g * r[q]).sum() / (g * g).sum()
    A = np.array([fit(a) for a in grid]); return v, A[np.abs(grid - x) < .6].max(), 1.4826 * np.median(np.abs(A - np.median(A)))
def draw(spectra, path):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); fig, ax = plt.subplots(2, 1, figsize=(11, 7.2)); wl = 846 + .025 * np.arange(961)
    for a, (sid, b, f, e, m), t in zip(ax, spectra, ("unexplained", "probably noise")):
        c = np.nanmedian(f); k = np.abs(np.arange(961) - b) < 105; a.errorbar(wl[k], f[k] / c, e[k] / c, fmt=".-", color="#222", ecolor="#b5bac2", lw=.8, ms=3, elinewidth=.8, label="Gaia spectrum"); a.plot(wl[k], m[k] / c, color="#c8452f", lw=1.6, label="fitted star")
        a.axvspan(wl[b] - .06, wl[b] + .06, color="#e9b949", alpha=.35, lw=0, label="bright line"); a.set_title(f"Gaia DR4 {sid}: {t}", loc="left", fontsize=12); a.set_ylabel("light (typical value = 1)"); a.set_xlim(wl[k][0], wl[k][-1])
    ax[0].legend(frameon=False, loc="lower left"); ax[1].set_xlabel("wavelength in the frame of the star (nm, vacuum)"); fig.tight_layout(); fig.savefig(path, dpi=130)
