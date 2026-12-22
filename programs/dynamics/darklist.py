"""Dark companions of the 100 pc sample: f (light test) against the value a single main-sequence companion, or an equal pair, would give for the same photocentre orbit."""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import mlr
Mg = np.linspace(-1, 17, 1800); Mm = mlr.mass(np.clip(Mg, 1, 16)); o = np.argsort(Mm); MG = lambda m: np.interp(m, Mm[o], Mg[o])
def fms(A, M1, MG1, k):
    """largest f a luminous companion (k equal stars) can have while reproducing A_phot; nan if none can"""
    m = np.linspace(.08, 1.6 * M1 * k, 4000); F = k * 10 ** (-.4 * (MG(m / k) - MG1)); l = F / (1 + F); A1 = m / (M1 + m) ** (2 / 3); f = 1 - l * (M1 + m) / m; ok = (A1 * f - A)[:-1] * (A1 * f - A)[1:] <= 0; return f[:-1][ok].max() if ok.any() else np.nan
r = pd.read_parquet("data/dynamics/vol/census2.parquet"); r = r[r.err.isna()] if "err" in r else r; r["MG1"] = r.G + 5 * np.log10(r.plx / 100); r["fs"] = [fms(a.A, a.M1, a.MG1, 1) for a in r.itertuples()]; r["fp"] = [fms(a.A, a.M1, a.MG1, 2) for a in r.itertuples()]
r["good"] = (r.n >= 50) & (r.nrv >= 12) & (r.rvj < 3) & ((r.hip == 0) | (r.lnL > r.lnL_nohip.fillna(-1e9) - 12)) & (r.P_hi / r.P_lo < 2.5) & (r.e < .93); r["dark1"] = r.good & ~(r.fs >= r.f_lo); r["dark2"] = r.dark1 & ~(r.fp >= r.f_lo)
acc = set(pd.read_parquet("data/dynamics/nssbulk/NssAccelerationAstro.parquet", columns=["source_id"]).source_id); r["acc"] = r.source_id.isin(acc); r.to_parquet("data/dynamics/vol/darklist.parquet")
print(len(r), "fitted", r.good.sum(), "good", r.dark1.sum(), "dark against one star", r.dark2.sum(), "also against a pair;", (r.dark2 & r.dm2.isna()).sum(), "without a DPAC companion mass")
print(r[r.dark1].sort_values("m2d", ascending=False)[["source_id", "G", "MG1", "plx", "M1", "n", "nrv", "hip", "P_lo", "P", "P_hi", "e", "f_lo", "f", "fs", "fp", "m2d_lo", "m2d", "m2", "dm2", "acc", "dark2"]].round(2).to_string())
