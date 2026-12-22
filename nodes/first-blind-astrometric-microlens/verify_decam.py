"""Independent brightness check with the Dark Energy Camera: three r exposures at the predicted peak (2017 January 20 and 21) against 2014 and 2016.
data/decam_r.csv: NOIRLab Source Catalog DR2 (4 and 8 arcsec apertures) and DECaPS1 (PSF fits) for the event star, its neighbour and constant isolated stars.
Each exposure gets a zero point linear in position and magnitude from comparison stars within 180 arcsec. Every comparison star is then run as the target."""
import os, numpy as np, pandas as pd
d = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "decam_r.csv")); TG, NB = 6054502667204629760, 6054502667204630656; EV = 57700
CUT = dict(aper4=(1.3, 1.0, .95), aper8=(.8, 1.0, .87), psf=(.8, .35, 1.0))  # magnitude range, colour range, share of the star in the light
def lens(m): v = ((m - 57936.375) / 365.25 + .455) / (37 / 365.25); z = v * v + 3.11 ** 2; return 2500 * np.log10((z + 2) / np.sqrt(z * (z + 4)))
def change(q, s, dm, dc, also=None):
    """Event minus baseline brightness (mmag) of star s and of its comparison stars."""
    q = q[q.mjd.isin(q.mjd[q.source_id == s])]; a = q[q.source_id == s].iloc[0]; q = q[(np.hypot(q.X - a.X, q.Y - a.Y) < 180) & ((q.bp_rp - a.bp_rp).abs() < dc) & (q.source_id != NB) | q.source_id.isin([s, also])]; p = q.pivot_table(index="source_id", columns="mjd", values="mag"); p = p[(p.notna().mean(axis=1) > .75) | p.index.isin([s, also])]
    m = p.values; x = q.groupby("source_id")[["X", "Y"]].first().loc[p.index]; x, y = (x.X.values - a.X) / 300, (x.Y.values - a.Y) / 300; mean = np.nanmedian(m - np.nanmedian(m, 0), 1); i = np.where(p.index == s)[0][0]; k = (np.abs(mean - mean[i]) < dm) & ~p.index.isin([s, also]); A = np.c_[np.ones(len(m)), x, y, mean - mean[i]]; mu = np.nanmean(m, 1); w = np.ones(len(m)); Z = np.zeros_like(m)
    for it in range(12):
        for j in range(m.shape[1]):
            u = k & np.isfinite(m[:, j]); r = m[:, j] - mu; b = np.linalg.lstsq(A[u] * w[u, None], r[u] * w[u], rcond=None)[0]
            for _ in range(3): e = r - A @ b; u = u & (np.abs(e) < 4 * 1.4826 * np.nanmedian(np.abs(e[u]))); b = np.linalg.lstsq(A[u] * w[u, None], r[u] * w[u], rcond=None)[0]
            Z[:, j] = A @ b
        mu = np.nanmedian(m - Z, 1); r = m - Z - mu[:, None]; w = 1 / np.hypot(1.4826 * np.nanmedian(np.abs(r), 1), .004)
    t = p.columns.values; b = t > EV; r = -1e3 * r; v = pd.Series(np.nanmean(r[:, b], 1) - np.nanmean(r[:, ~b], 1), p.index); c = v[k & (np.isfinite(r[:, b]).sum(1) >= 2)].dropna(); return v[s] - c.median(), c - c.median(), t, r[i], ((v[also] - c.median(), np.nanstd(r[list(p.index).index(also)], ddof=2) * np.sqrt(1 / b.sum() + 1 / (~b).sum())) if also else None)
if __name__ == "__main__":
    print("\nDECam r, 2017 January 20 and 21 against 2014 and 2016"); H = {}
    for nm, (dm, dc, dil) in CUT.items():
        q = d[d.phot == nm]; v, c, t, r, n = change(q, TG, dm, dc, NB if nm == "psf" else None); b = t > EV; f = dil * (lens(t[b]).mean() - lens(t[~b]).mean()); H[nm] = {TG: v}
        for s in q.source_id[(q.G - q.G[q.source_id == TG].iloc[0]).abs() < 1].unique():
            m = q.mjd[q.source_id == s]
            if s in (TG, NB) or (m > EV).sum() < 2 or (m < EV).sum() < 3: continue
            try: a, e = change(q, s, dm, dc)[:2]
            except Exception: continue
            if len(e) >= 12: H[nm][s] = a
        h = pd.Series(H[nm]).drop(TG).dropna(); print("  %s: star %+.1f mmag (forecast %+.1f), its comparison stars scatter %.1f (68%%, n %d); %d stars run as targets: 68%% %.1f, as bright or brighter %d" % (nm, v, f, (c.quantile(.84) - c.quantile(.16)) / 2, len(c), len(h), (h.quantile(.84) - h.quantile(.16)) / 2, (h >= v).sum()))
        if nm == "psf": print("  neighbour (G = 17) by PSF fit: %+.0f +- %.0f mmag (error from its scatter between exposures)" % n)
        print("     each exposure:", "  ".join("%.3f %+.1f" % z for z in zip(t, r)))
    m = pd.DataFrame(H).dropna().mean(axis=1); h = m.drop(TG); print("  mean of the three measurements: star %+.1f; %d stars run as targets: 68%% %.1f, standard deviation %.1f, as bright or brighter %d, as far off either way %d" % (m[TG], len(h), (h.quantile(.84) - h.quantile(.16)) / 2, h.std(), (h >= m[TG]).sum(), (h.abs() >= m[TG]).sum()))
