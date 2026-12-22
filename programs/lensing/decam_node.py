"""Writes the DECam table of the node: r photometry of the event star, its neighbour and all constant, isolated comparison candidates."""
import sys; sys.path[:0] = ["programs/lensing", "."]
import numpy as np, pandas as pd, decam2 as E
C = dict(aper4=(5, 2), aper8=(3, 3), psf=(5, 2)); g = E.G.set_index("source_id"); const = set(g.index[(g.rms < .02) & (g.ruwe < 1.4)]); NB = 6054502667204630656; o = []
for nm, (q, mag, dil) in E.tables().items():
    k = E.iso(*C[nm]) & const | {E.TG} | ({NB} if nm == "psf" else set()); q = q[q.star.isin(k) & ((g.g.reindex(q.star).values - g.g[E.TG]) < 2.4)]; o.append(pd.DataFrame(dict(phot=nm, source_id=q.star, mjd=q.mjd.round(5), mag=q[mag].round(5))))
o = pd.concat(o); x = g.loc[o.source_id]; o["X"], o["Y"], o["G"], o["bp_rp"] = x.X.round(1).values, x.Y.round(1).values, x.g.round(3).values, x.c.round(3).values; o.to_csv("nodes/first-blind-astrometric-microlens/data/decam_r.csv", index=False); print(len(o), o.source_id.nunique(), o[o.source_id == NB].shape)
