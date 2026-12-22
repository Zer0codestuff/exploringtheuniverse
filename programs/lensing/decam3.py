"""Tail of the DECam test: every Gaia-constant star of similar brightness in the field is run as the target with the frozen recipe of decam2 (own comparison stars within 180 arcsec)."""
import sys; sys.path[:0] = ["programs/lensing", "."]
import numpy as np, pandas as pd, decam as D, decam2 as E
T = E.tables(); C = dict(aper4=(1.3, 1.), psf=(.8, .35), aper8=(.8, 1.)); ISO = dict(aper4=(5, 2), psf=(5, 2), aper8=(3, 3)); G = E.G.set_index("source_id"); const = set(G.index[(G.rms < .02) & (G.ruwe < 1.4)]); TG = E.TG; rows = []
for nm, (q, mag, dil) in T.items():
    dm, dc = C[nm]; keep = E.iso(*ISO[nm]) & const; full = q.groupby("star").ex.nunique(); near = [s for s in keep if s in full.index and abs(G.g[s] - G.g[TG]) < 1.0]
    for s in [TG] + near:
        E.TG = D.TG = s; w = q.assign(X=q.X - G.X[s], Y=q.Y - G.Y[s]); m = w[w.star == s]; nb = (m.mjd > 57700).sum(); na = (m.mjd < 57700).sum()
        if nb < 2 or na < 3: continue
        try: a, md, sg, S, f = E.run(w, mag, dil, 180, dm, keep, dc)
        except Exception: continue
        if len(S) >= 12: rows.append((nm, s, nb, na, a - md, sg, len(S), G.g[s], G.c[s]))
o = pd.DataFrame(rows, columns="phot star nb na dv sig n g c".split()); o.to_csv("data/lensing/decam/null.csv", index=False)
for nm, h in o.groupby("phot"):
    t = h[h.star == TG].iloc[0]; r = h[h.star != TG]; r3 = r[r.nb == t.nb]
    for lab, z in (("all", r), ("same number of event frames", r3)): print("%s target %+.1f mmag (%d event frames); null %s: %d stars, median %+.1f, 68%% %.1f, std %.1f; as bright or brighter %d, beyond either way %d" % (nm, t.dv, t.nb, lab, len(z), z.dv.median(), (z.dv.quantile(.84) - z.dv.quantile(.16)) / 2, z.dv.std(), (z.dv >= t.dv).sum(), (z.dv.abs() >= t.dv).sum()))
p = o.pivot_table(index="star", columns="phot", values="dv").dropna(); m = p.mean(axis=1); r = m.drop(TG); print("mean of the three: target %+.1f; %d null stars, 68%% %.1f, std %.1f, as bright or brighter %d, beyond either way %d" % (m[TG], len(r), (r.quantile(.84) - r.quantile(.16)) / 2, r.std(), (r >= m[TG]).sum(), (r.abs() >= m[TG]).sum())); print(p[m.abs() > 8].round(1).join(G[["g", "c", "rms", "ruwe"]]).to_string())
