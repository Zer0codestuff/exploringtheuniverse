"""Frozen selection for channel A. margin = [best non-lens astrometry + constant light] - joint lens, for the real (p) and the mirror (m) lens."""
import numpy as np, pandas as pd, glob, os
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
C = dict(margin=60., d5=60., d9=20., dphot=30., dast=-15., rast=2., rphot=2.5, ksig=3., ek=.25, nev=4, tE=.05, u0=6.)      # frozen 2026-12-21 22:56 on 9500 injections and mirror lenses only
def feats(d, s):
    """Selection features for lens sign s ('p' real, 'm' mirror)."""
    f = pd.DataFrame(index=d.index); g = 1. if s == "p" else -1.; alt = np.fmin(np.fmin(np.fmin(d.s_c5, d.s_c7), np.fmin(d.s_c9, d.s_co)), d.ck)
    f["margin"] = alt + d[s + "_c0"] - d[s + "_c"]; f["dphot"] = d[s + "_c0"] - d[s + "_cp"]; f["d5"] = d.s_c5 - d[s + "_ca"]; f["d9"] = d.s_c9 - d[s + "_ca"]; f["dast"] = alt - d[s + "_ca"]; f["rast"] = d[s + "_ca"] / (d.s_nt - 10); f["rphot"] = d[s + "_cp"] / (d.nph - 4)
    f["dk"] = np.abs(g * d[s + "_k"] - 1) / d[s + "_ek"]; f["ek"] = d[s + "_ek"]; f["nev"] = np.minimum(d.nev, d.nevp); f["tE"] = d[s + "_tE"]; f["u0"] = np.abs(d[s + "_u0"]); f["M"] = d[s + "_thE"] / 8.144 / d[s + "_piE"]; f["rms"] = d[s + "_rms"]; f["mu"] = d[s + "_thE"] / d[s + "_tE"]; f["best"] = d[s + "_c"] <= np.minimum(d.p_c, d.m_c); return f
def passed(f, c=C):
    return f.best & (f.margin > c["margin"]) & (f.dphot > c["dphot"]) & (f.d5 > c["d5"]) & (f.d9 > c["d9"]) & (f.dast > c["dast"]) & (f.rast < c["rast"]) & (f.rphot < c["rphot"]) & (f.dk < c["ksig"]) & (f.ek < c["ek"]) & (f.nev >= c["nev"]) & (f.tE > c["tE"]) & (f.u0 < c["u0"])
def tier1(f):
    """Frozen 2026-12-21 23:10: base cuts, physical lens (0.05 < M < 150 Msun, 0.5 < mu < 80 mas/yr) and either a light curve signal above 7 mmag rms or an astrometric win over every orbit."""
    return passed(f) & (f.M > .05) & (f.M < 150) & (f.mu > .5) & (f.mu < 80) & ((f.rms > .007) | (f.dast > 0))
def load(): F = glob.glob(R + "/data/lensing/ja20/*.parquet"); return pd.concat([pd.read_parquet(f) for f in F], ignore_index=True), len(F)
