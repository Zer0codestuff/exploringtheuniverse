"""DECam ensemble photometry of the event star: NSC DR2 8-arcsec apertures (contain the G = 17 neighbour) and DECaPS1 PSF fluxes. For each exposure a zero point linear in position and colour is fitted to comparison stars; every comparison star is also run as a target to get the real error."""
import numpy as np, pandas as pd
R0, D0 = 184.5621, -62.37786; C = np.cos(np.radians(D0))
def ens(d, mag, dm=1.3, rad=360.):
    """d: columns star, ex, mjd, X, Y (arcsec), mag. Iterative: star means + per-exposure plane."""
    d = d[d.ex.isin(d.ex[d.star == TG])]; p = d.pivot_table(index="star", columns="ex", values=mag, aggfunc="mean"); XY = d.groupby("star")[["X", "Y"]].median().loc[p.index]; t = d.groupby("ex").mjd.first()[p.columns].values; good = p.notna().mean(axis=1) > .75; good |= p.index == TG; p = p[good]; XY = XY[good]; m = p.values; x, y = XY.X.values / 300, XY.Y.values / 300; r = np.hypot(x, y) * 300; mean = np.nanmedian(m - np.nanmedian(m, 0), 1); tg = np.where(p.index == TG)[0][0]; cmpk = (r < rad) & (np.abs(mean - mean[tg]) < dm) & (np.arange(len(p)) != tg); Z = np.zeros_like(m); mu = np.nanmean(m, 1); w = np.ones(len(p))
    A = np.c_[np.ones(len(p)), x, y, mean - mean[tg]]
    for it in range(12):
        for j in range(m.shape[1]):
            k = cmpk & np.isfinite(m[:, j]) & np.isfinite(mu); q = m[:, j] - mu; b = np.linalg.lstsq(A[k] * w[k, None], q[k] * w[k], rcond=None)[0]
            for _ in range(3): s = q - A @ b; sd = 1.4826 * np.nanmedian(np.abs(s[k])); k &= np.abs(s) < 4 * sd; b = np.linalg.lstsq(A[k] * w[k, None], q[k] * w[k], rcond=None)[0]
            Z[:, j] = A @ b
        mu = np.nanmedian(m - Z, 1); res = m - Z - mu[:, None]; sg = 1.4826 * np.nanmedian(np.abs(res), 1); w = 1 / np.hypot(sg, .004)
    return t, 1e3 * res, tg, cmpk, sg
def lens(t):
    u2 = ((t + .455) / (37 / 365.25)) ** 2 + 3.11 ** 2; return 2500 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4)))
def report(name, d, mag, dil, dm=1.3):
    """dil: share of the target in the measured light. The r exposure of MJD 57461.290 (seeing 0.91 arcsec) is saturated for stars this bright (see sat) and is left out of the amplitude for every star."""
    for f, g in d.groupby("f"):
        if f not in "gr": continue
        t, r, tg, k, sg = ens(g, mag, dm); yr = (t - 57936.375) / 365.25; o = np.argsort(t); print(f"\n{name} {f}: {k.sum()} comparison stars, median scatter {1e3*np.median(sg[k]):.1f} mmag"); L = lens(yr) * dil; b = L < 3; bad = (np.abs(t - 57461.290) < .001) & (f == "r")
        amp = lambda q: np.nan if not (np.isfinite(q[~b]).any() and np.isfinite(q[b & ~bad]).any()) else (lambda k_: np.polyfit(L[k_], -q[k_], 1)[0])(np.isfinite(q) & ~bad)
        for j in o: c = r[k, j]; print("  t %+.3f MJD %.3f  target %+6.1f mmag  (comparison scatter %.1f)  lens forecast %+.1f" % (yr[j], t[j], -r[tg, j], 1.4826 * np.nanmedian(np.abs(c)), L[j]))
        a = amp(r[tg]); q = np.array([amp(r[i]) for i in np.where(k)[0]]); q = q[np.isfinite(q)]; e = (np.quantile(q, .84) - np.quantile(q, .16)) / 2; pk = np.abs(L) > 3; dl = lambda q: -np.nanmean(q[pk]) + np.nanmean(q[~pk & ~bad]); D = np.array([dl(r[i]) for i in np.where(k)[0]]); D = D[np.isfinite(D)]; print("  event minus baseline %+.1f +- %.1f mmag, forecast %+.1f; comparison stars beyond it either way: %d of %d" % (dl(r[tg]), (np.quantile(D, .84) - np.quantile(D, .16)) / 2, np.mean(L[pk]) - np.mean(L[~pk & ~bad]), (np.abs(D - np.median(D)) >= abs(dl(r[tg]))).sum(), len(D)))
        print("  amplitude of the lens light curve %.2f +- %.2f (68%% scatter of the comparison stars run as targets); median %.2f; fraction of %d comparison stars above it: %.3f" % (a, e, np.median(q), len(q), (q >= a).mean()))
if __name__ == "__main__":
    n = pd.read_csv("data/lensing/decam/nsc.csv"); n = n[n.exposure.str.startswith("c4d")]; n["X"], n["Y"] = (n.ra - R0) * C * 3600, (n.dec - D0) * 3600
    o = n.groupby("objectid")[["X", "Y"]].median(); TG = np.hypot(o.X, o.Y).idxmin(); print("NSC target", TG, o.loc[TG].round(2).to_dict()); n = n.assign(star=n.objectid, ex=n.exposure, f=n["filter"]); report("NSC 8 arcsec aperture", n, "mag_aper8", .87); report("NSC 4 arcsec aperture", n, "mag_aper4", .95)
    try:
        d = pd.read_csv("data/lensing/decam/decaps1.csv"); d = d[d.flux > 0]; d["X"], d["Y"] = (d.ra - R0) * C * 3600, (d.dec - D0) * 3600; from scipy.spatial import cKDTree; s = o.reset_index(); k = cKDTree(s[["X", "Y"]].values).query(d[["X", "Y"]].values); d = d[k[0] < .7].assign(star=s.objectid.values[k[1][k[0] < .7]]); d["ex"] = d.mjd_obs.round(4).astype(str); d["mjd"] = d.mjd_obs; d["f"] = d.filterid; d["im"] = -2.5 * np.log10(d.flux / d.exptime); print(d.groupby(["f", "ex"]).size().to_string()); report("DECaPS1 PSF", d, "im", 1.)
    except Exception as ex: print("DECaPS1", repr(ex)[:300])
