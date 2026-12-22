"""False-acceleration rate: same 5p/7p code on stars matched to HD 7977 (G 8.4 to 9.4, BP-RP 0.45 to 1.1, within 9 deg). Usage: false_acc.py [nproc]"""
import os, sys, numpy as np, pandas as pd, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import cdnraw as C; from gdr4 import fit
def one(i):
    try:
        b = C.load(i); a, z = fit.linear(b, 1), fit.linear(b, 2); p, e = z["p"], z["err"]
        return i, len(b), a["jitter"], z["jitter"], z["lnL"] - a["lnL"], p["accra"], e["accra"], p["accdec"], e["accdec"], z["chi2"]
    except Exception as x: return (i,) + (np.nan,) * 9
if __name__ == "__main__":
    m = pd.read_parquet("data/dynamics/match7977.parquet"); ids = [int(x[:-8]) for x in os.listdir(C.RAW)]; ids = [i for i in ids if i in set(m.source_id) | {510911618569239040}]
    with mp.Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 5) as p: r = pd.DataFrame(p.map(one, ids, 8), columns="source_id n j5 j7 dlnL ax eax ay eay chi7".split())
    r = r.merge(m, on="source_id", how="left"); r["acc"] = np.hypot(r.ax, r.ay); r["sig"] = np.hypot(r.ax / r.eax, r.ay / r.eay); r.to_parquet("data/dynamics/false_acc.parquet")
    h = r[r.source_id == 510911618569239040].iloc[0]; c = r[(r.source_id != 510911618569239040) & (r.n > 30)]; print("HD 7977 from the bulk file: n %d dlnL %.1f acc %.3f sig %.1f j7 %.3f | controls %d" % (h.n, h.dlnL, h.acc, h.sig, h.j7, len(c)))
    print(c[["j5", "j7", "dlnL", "acc", "sig"]].quantile([.05, .5, .84, .9, .95, .99]).round(3).to_string())
    big = c[(c.dlnL >= h.dlnL) & (c.acc >= h.acc)]; print("controls with both dlnL and acceleration as large: %d" % len(big)); s = c[(c.dlnL > 30)].copy(); s["listed"] = s.astrometry_origin.fillna("").str.startswith("nss")
    print("dlnL>30: %d of %d, of which in a DPAC NSS solution %d, plx>10 mas %d" % (len(s), len(c), s.listed.sum(), (s.parallax > 10).sum()))
    print(s.sort_values("dlnL", ascending=False)[["source_id", "phot_g_mean_mag", "parallax", "ruwe", "j5", "j7", "dlnL", "ax", "ay", "sig", "astrometry_origin"]].head(30).round(3).to_string())
