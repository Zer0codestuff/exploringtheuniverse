"""SkyMapper DR4 night of 2017 March 11 (t = -0.309) against all other nights for the event star, with the same difference computed for comparison stars."""
import numpy as np, pandas as pd, decam as D
d = pd.read_csv("data/lensing/skym/f.csv"); d = d[(d["flags"] < 4) & (d.e_mag_psf < .15)]; TG = 339455844; m = d.drop_duplicates("object_id").set_index("object_id"); X, Y = (m.raj2000 - D.R0) * D.C * 3600, (m.dej2000 - D.D0) * 3600; L = lambda t: D.lens((t - 57936.375) / 365.25); R = {}
for f, g in d.groupby("filter"):
    p = g.pivot_table(index="object_id", columns="image_id", values="mag_psf"); 
    p = p.loc[:, p.loc[TG].notna() & (p.notna().sum() > 40)]; p = p[p.notna().mean(axis=1) > .7]; t = g.groupby("image_id").date.first()[p.columns].values; med = p.median(axis=1); k = ((med - med[TG]).abs() < 1.2) & (p.index != TG); x, y = X[p.index].values / 600, Y[p.index].values / 600; A = np.c_[np.ones(len(p)), x, y, med - med[TG]]; mu = med.values.copy(); M = p.values; Z = np.zeros_like(M)
    for it in range(8):
        for j in range(M.shape[1]):
            q = M[:, j] - mu; u = k.values & np.isfinite(q)
            for _ in range(4): b = np.linalg.lstsq(A[u], q[u], rcond=None)[0]; s = q - A @ b; u = u & (np.abs(s) < 4 * 1.4826 * np.nanmedian(np.abs(s[u])))
            Z[:, j] = A @ b
        mu = np.nanmedian(M - Z, 1)
    r = -1e3 * (M - Z - mu[:, None]); e = np.abs(t - 57823.615) < .01
    if e.sum() == 0: continue
    dv = pd.Series(np.nanmean(r[:, e], 1) - np.nanmean(r[:, ~e], 1), p.index); c = dv[k].dropna(); s = (c.quantile(.84) - c.quantile(.16)) / 2; R[f] = dv.where(k | (dv.index == TG)) / 1.; print("%s: target %+.1f mmag, comparison 68%% %.1f (%d stars, %d other frames), forecast %+.1f" % (f, dv[TG], s, len(c), (~e).sum(), L(t[e]).mean() - L(t[~e]).mean())); R[f].attrs["s"] = s
o = pd.DataFrame(R); w = 1 / pd.Series({f: R[f].attrs["s"] for f in R}) ** 2; z = (o * w).sum(axis=1) / (o.notna() * w).sum(axis=1); z = z[o.notna().sum(axis=1) >= 4]; c = z.drop(TG); print("weighted mean of the filters: target %+.1f, comparison 68%% %.1f, %d stars, as bright or brighter %d" % (z[TG], (c.quantile(.84) - c.quantile(.16)) / 2, len(c), (c >= z[TG]).sum()))
