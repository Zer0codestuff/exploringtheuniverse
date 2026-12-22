"""Chance probability that an unrelated light curve matches the bump forecast by the astrometry: chance.py source_id nfiles. For the target and for every comparison star (|dG| < .7, 60+ points) take the best improvement in light-curve chi2 over a constant,
maximised over the astrometry-only posterior draws (shape, time and height all fixed by the motion, no free amplitude). Real sampling and noise of each comparison star. Also: the target's own light curve shifted in time."""
import sys, os, glob, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import look, store, lc, ofit
sid = int(sys.argv[1]); z = np.load(f"{R}/data/lensing/blind_{sid}.npz"); P = z["P"][:400]; r, v, tp, m, ra, de = look.get(sid)
def gain(t, y):
    k = np.isfinite(y); t, y = t[k], 1e3 * (np.median(y[k]) - y[k]); sg = max(1.4826 * np.median(np.abs(y)), 1.5); k = np.abs(y) < 60; t, y = t[k], y[k]; u2 = ((t[None] - P[:, :1]) / np.exp(P[:, 1:2])) ** 2 + P[:, 2:3] ** 2; D = 2500 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4))); f = lambda x: (np.minimum(((x - np.median(x, -1, keepdims=True)) / sg) ** 2, 25)).sum(-1); g = f(y[None]) - f(y[None] - D); return g.max(), g.mean(), sg
G0 = gain(tp, m); print(sid, "target: best gain %.1f, posterior mean gain %.1f, sigma %.2f" % G0)
sh = [gain(tp + a, m)[0] for a in np.arange(-3, 3.01, .05) if abs(a) > .35]; print("own light curve shifted: largest", np.round(max(sh), 1), "of", len(sh))
F = sorted(glob.glob(store.OUT + "/src/*.parquet"), key=lambda f: abs(int(os.path.basename(f)[:4], 16) - int(r.file[:4], 16)) if False else f != f"{store.OUT}/src/{r.file}.parquet")[:int(sys.argv[2])]; O = []; ix = lc.index()
for f in F:
    import pandas as pd
    s = pd.read_parquet(f, columns=["source_id", "g"]); I = s.source_id.values[(np.abs(s.g - r.g) < .7).values][:1500]; I = I[I != sid]
    try: L = lc.get(I, ix)
    except Exception as e: continue
    for i in L: a, b = L[i]; O.append((*gain(a, b), i)) if len(a) >= 60 else None
O = np.array(O, float); print(len(F), "files,", len(O), "comparison stars; best gain above target:", (O[:, 0] >= G0[0]).sum(), " mean gain above target:", (O[:, 1] >= G0[1]).sum(), " top", np.round(np.sort(O[:, 0])[::-1][:6], 1), "99.9%%: %.1f" % np.quantile(O[:, 0], .999)); np.save(f"{R}/data/lensing/chance_{sid}.npy", O)
