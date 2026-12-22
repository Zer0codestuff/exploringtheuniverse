"""ASAS-SN V: amplitude of the lens light curve in raw mmag, per camera, after removing the field's common change night by night; comparison stars give the error. The star supplies 39 percent of the light in the aperture (V 15.19 expected from Gaia, 14.16 measured), so 1.0 means 0.39 times the lens light curve."""
import glob, os, numpy as np, pandas as pd, decam as D
TG = 6054502667204629760; T = {}
for f in glob.glob("data/lensing/asassn/v3/[0-9]*.csv"):
    d = pd.read_csv(f, comment="#"); d = d[(d.band == "V") & (d.quality == 0) & (d.detected == 1)]
    if len(d) > 400: d["r"] = -1e3 * (d.mag - d.groupby("camera").mag.transform("median")); T[int(os.path.basename(f)[:-4])] = d.set_index(["camera", "image_num"])[["bjd", "r"]]
P = pd.DataFrame({s: q.r[~q.index.duplicated()] for s, q in T.items()}); t = pd.concat([q.bjd for q in T.values()]); t = t[~t.index.duplicated()].reindex(P.index); yr = (t.values - 2457936.875) / 365.25; k = np.isfinite(P).sum(axis=1).values > .5 * P.shape[1]; P, yr = P[k], yr[k]; cam = P.index.get_level_values(0).values
P = P.where(P.sub(P.median(axis=1), axis=0).abs() < 200); cm = P.drop(columns=TG).median(axis=1); R = P.sub(cm, axis=0); L = D.lens(yr); cs = np.unique(cam)
def amp(r):
    g = np.isfinite(r); A = np.c_[[L * .39] + [(cam == c) * 1. for c in cs] + [(cam == c) * yr for c in cs]].T
    for _ in range(4): b = np.linalg.lstsq(A[g], r[g], rcond=None)[0]; s = r - A @ b; g = g & (np.abs(s) < 3.5 * 1.4826 * np.median(np.abs(s[g])))
    C = np.linalg.pinv(A[g].T @ A[g]) * s[g].var(); return b[0], np.sqrt(C[0, 0]), g.sum()
a = {s: amp(R[s].values) for s in R}; o = pd.DataFrame(a, index=["amp", "err", "n"]).T; c = o.drop(TG); print("%d comparison stars; white-noise error %.2f; scatter 68%% %.2f, median %.2f" % (len(c), c.err.median(), (c.amp.quantile(.84) - c.amp.quantile(.16)) / 2, c.amp.median())); print("target amplitude %.2f (white-noise error %.2f, %d points); as high or higher %d" % (*o.loc[TG], (c.amp >= o.amp[TG]).sum()))
o["L"] = [float(np.nansum(L * np.isfinite(R[s].values))) for s in o.index]; print(cs, "points used by the target near the peak:", int((np.isfinite(R[TG].values) & (L > 7)).sum()), " stars with as many: %d, scatter 68%% %.2f" % ((lambda q: (len(q), (q.amp.quantile(.84) - q.amp.quantile(.16)) / 2))(c[c.n > .8 * o.n[TG]])))
