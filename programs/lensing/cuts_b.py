"""Frozen selection of channel B (2026-12-22 04:50), set on the 40,000 lens injections and 20,000 binaries only, before reading any real candidate."""
import os, glob, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
C = dict(margin=30., nev=4, ein=4, eside=3, sL=.11, rast=1.5, Mlo=.5, Mhi=1000., mlo=.5, mhi=100., k=3.)
def feats(d):
    f = pd.DataFrame(index=d.index); alt = np.minimum.reduce([d.vK, d.v9, d.v5, d.vH]); f["margin"] = alt - d.vL; f["mK"] = d.vK - d.vL; f["mH"] = d.vH - d.vL; f["m9"] = d.v9 - d.vL; f["nev"] = d.nev; f["ein"] = d.ein; f["side"] = np.minimum(d.eout // 1000, d.eout % 1000); f["sL"] = d.sL; f["rast"] = d.p_ca / (d.s_nt - 10); f["M"] = d.p_thE / 8.144 / d.p_piE; f["mu"] = d.p_thE / d.p_tE; f["u0"] = d.p_u0.abs(); f["dphot"] = d.p_c0 - d.p_cp; f["rms"] = d.p_rms; return f
def passed(f, c=C): return (f.margin > c["margin"]) & (f.nev >= c["nev"]) & (f.ein >= c["ein"]) & (f.side >= c["eside"]) & (f.sL < c["sL"]) & (f.rast < c["rast"]) & f.M.between(c["Mlo"], c["Mhi"]) & f.mu.between(c["mlo"], c["mhi"])
def load(): F = glob.glob(R + "/data/lensing/jb/*.parquet"); return pd.concat([pd.read_parquet(f) for f in F], ignore_index=True), len(F)
