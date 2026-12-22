"""Does the Gaia-only lens model predict the ground-based light curve? indep_fit.py source_id ...
ASAS-SN V and g, ZTF g and r. Field changes common to the comparison stars are removed per exposure (or per night), each camera or series has its own level; ONE amplitude in units of the Gaia-only forecast. Every comparison star gets the same fit: that scatter is the error.
share = part of the light in the ASAS-SN pixels that belongs to the star, from Gaia (all stars of the archive are not in the pixel model, so it is estimated from expected and measured magnitude)."""
import sys, glob, json, os; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]
import numpy as np, pandas as pd, ephem
def lens(s, t, ra, de):
    d = pd.read_parquet(f"data/ogle/nest/A{s}_1.parquet"); q = d.iloc[d.lnL.argmax()]; E, N = ephem.factors(t * ephem.YR + ephem.TREF, ra, de); ph = np.arctan2(q.pE, q.pN); h = np.hypot(q.pE, q.pN); x = (t - q.t0) / (q.tE / 365.25); a, c = np.sin(ph), np.cos(ph); u2 = (x * a + q.u0 * c - h * E) ** 2 + (x * c - q.u0 * a - h * N) ** 2; return (u2 + 2) / np.sqrt(u2 * (u2 + 4))
def asn(o, band):
    T = {}
    for f in glob.glob(o + "/asn_*.csv"):
        try: d = pd.read_csv(f, comment="#")
        except Exception: continue
        d = d[(d.band == band) & (d.quality == 0) & (d.detected == 1)]
        if len(d) > 150: T[int(f.split("_")[-1][:-4])] = pd.Series(d.mag.values, pd.MultiIndex.from_arrays([d.camera, d.bjd.round(4) - 2457936.875])).groupby(level=[0, 1]).mean()
    return T
def ztf(o, band):
    """ZTF magnitudes with the archive's colour term: PS1 magnitude = mag + clrcoeff * (g - r), g - r from the star's own medians (corrected, two passes; stars seen in one band only get the median colour of the field)."""
    T, J, GR = {}, {}, {}
    for f in glob.glob(o + "/ztf_*.json"):
        s = int(f.split("_")[-1][:-5]); J[s] = json.load(open(f)); m = {}
        for b in ("zg", "zr"):
            x = [q for v in J[s].values() if v["meta"]["filter"] == b for q in v["lc"] if np.isfinite(q["mag"])]
            if len(x) > 10: m[b] = np.median([q["mag"] for q in x]), np.median([q.get("clrcoeff", 0.) for q in x])
        if len(m) == 2: GR[s] = (m["zg"][0] - m["zr"][0]) / (1 - (m["zg"][1] - m["zr"][1]))
    mid = np.median(list(GR.values())) if GR else 0.
    for s, js in J.items():
        for k, v in js.items():
            if v["meta"]["filter"] != band: continue
            x = pd.DataFrame(v["lc"]); x = x[x.catflags == 0] if "catflags" in x else x; c = x.clrcoeff.fillna(x.clrcoeff.median()) * GR.get(s, mid) if "clrcoeff" in x else 0.; z = pd.Series((x.mag + c).values, pd.MultiIndex.from_arrays([[k[:3] + k[4:6]] * len(x), x.mjd.round(4) - 57936.375])).groupby(level=[0, 1]).mean(); T[s] = pd.concat([T[s], z]) if s in T else z
    return T
def run(s, T, g, lab, share):
    P = pd.DataFrame(T); 
    if s not in P: return print("  ", lab, "no data")
    P = P[P[s].notna()]; P = P.loc[:, P.notna().mean() > .5] if lab[0] == "A" else P.loc[:, P.notna().mean() > .4]
    if P.shape[1] < 4 or s not in P: comp = 0
    else: comp = P.shape[1] - 1
    cam = P.index.get_level_values(0).values.astype(str); t = P.index.get_level_values(1).values / 365.25; M = P.values * 1e3; j = list(P.columns).index(s)
    for c in np.unique(cam): k = cam == c; M[k] -= np.nanmedian(M[k], 0)
    if comp >= 3:
        O = np.delete(M, j, 1); cm = np.nanmedian(O, 1); M = M - np.where(np.isfinite(cm), cm, 0)[:, None]
    A = lens(s, t, *g.loc[s, ["ra", "dec"]]); L = 2500 * np.log10(share * (A - 1) + 1); cs = [c for c in np.unique(cam) if (cam == c).sum() > 12]; use = np.isin(cam, cs); X = np.c_[-L, np.stack([(cam == c) * 1. for c in cs], 1)]
    def fit(y):
        k = np.isfinite(y) & use & (np.abs(y) < 700)
        for _ in range(6): b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; z = y - X @ b; k = np.isfinite(y) & use & (np.abs(z) < 4 * 1.4826 * np.median(np.abs(z[k])))
        C = np.linalg.pinv(X[k].T @ X[k]) * z[k].var(); X0 = X[k][:, 1:]; b0 = np.linalg.lstsq(X0, y[k], rcond=None)[0]; return b[0], np.sqrt(C[0, 0]), k.sum(), ((y[k] - X0 @ b0) ** 2).sum() / z[k].var() - k.sum(), z[k].std()
    if use.sum() < 40 or L[use].max() < .3 * L.max(): pass
    a, e, n, dc, sc = fit(M[:, j]); N = np.array([fit(M[:, i])[0] for i in range(M.shape[1]) if i != j]); q = (np.quantile(N, .84) - np.quantile(N, .16)) / 2 if comp >= 8 else np.nan
    print("   %-9s n %4d scatter %5.1f mmag, forecast peak in the data %6.1f mmag | amplitude %.2f +- %.2f (white) +- %.2f (%d comparison stars; %d as high) | chi2 gain over flat %.0f" % (lab, n, sc, L[use].max(), a, e, q, comp, (N >= a).sum(), dc)); return a, np.nanmax([e, q])
if __name__ == "__main__":
    for s in map(int, sys.argv[1:]):
        o = f"data/lensing/indep/{s}"; g = pd.read_csv(o + "/stars.csv").set_index("source_id"); t = g.loc[s]; print(s, "G %.2f" % t.gm); R = []; V = t.gm + .0270 - .0142 * t.col + .2156 * t.col ** 2 - .0143 * t.col ** 3; gg = V + .35 * (t.col - .3) + .02
        for b, ex in (("V", V), ("g", gg)):
            T = asn(o, b); sh = float(np.clip(10 ** (-.4 * (ex - T[s].median())), .05, 1)) if s in T else 1.; print("   share of the light %.2f" % sh) if s in T else None; r = run(s, T, g, "ASAS-SN " + b, sh); R += [r] if r else []
        for b in ("zg", "zr"): T = ztf(o, b); r = run(s, T, g, "ZTF " + b[1], 1.) if T else None; R += [r] if r else []
        if R: a, e = np.array(R).T; w = 1 / e ** 2; print("   ALL: %.2f +- %.2f of the forecast, chi2 about it %.1f for %d series" % ((a * w).sum() / w.sum(), w.sum() ** -.5, ((a - (a * w).sum() / w.sum()) ** 2 * w).sum(), len(a)))
