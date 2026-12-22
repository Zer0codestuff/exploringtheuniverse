"""Is a bump or fade shared by the neighbourhood? common.py source_id : median G residual of comparison stars (same store file, |dG| < 1, within 0.6 deg) in the same visits, and how unusual the target's largest excursions are."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import look, store, lc, chan_a
sid = int(sys.argv[1]); r, v, tp, m, ra, de = look.get(sid); s = store.load(r.file)[1]; d = np.hypot((s.ra0 - ra) * np.cos(np.radians(de)), s.dec0 - de); k = (d < .6) & (np.abs(s.g - r.g) < 1) & (s.source_id != sid); I = s.source_id.values[k.values]; L = lc.get(I); C = []; X = {}
vis = np.cumsum(np.r_[0, np.diff(tp) > .012]); T = np.array([tp[vis == j].mean() for j in range(vis.max() + 1)]); Y = 1e3 * (np.median(m) - np.array([m[vis == j].mean() for j in range(vis.max() + 1)]))
for i in I:
    if int(i) not in L: continue
    a, b = L[int(i)]; g = np.isfinite(b); a, b = a[g], b[g]
    if len(a) < 40: continue
    C.append([1e3 * (np.median(b) - b[np.abs(a - t) < .012].mean()) if (np.abs(a - t) < .012).any() else np.nan for t in T])
C = np.array(C); sd = 1.4826 * np.nanmedian(np.abs(C), axis=1); q = C[sd < np.nanpercentile(sd, 60)]; print(len(C), "comparison stars, quiet half", len(q), "median scatter %.1f mmag" % np.nanmedian(sd)); med = np.nanmedian(q, 0); e = 1.2533 * 1.4826 * np.nanmedian(np.abs(q - med), 0) / np.sqrt(np.isfinite(q).sum(0))
for t, y, c, f in zip(T, Y, med, e):
    if abs(y) > 4 or abs(c) > 2: print("t %.3f target %+6.1f  field %+5.1f +- %.1f mmag" % (t, y, c, f))
np.savez(f"{R}/data/lensing/common_{sid}.npz", T=T, med=med, e=e)
