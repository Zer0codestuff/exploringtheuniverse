"""Residual hidden-companion templates from the epoch injections, one per veto level and acceleration bin.
Levels: C1 catalogue cuts only (RUWE < 1.4); C2 epoch veto at 1% false alarm per star; C3 at 10%. CLI: wbtrip.py NPROC -> data/dynamics/wbtt_inj.npz"""
import os, sys, time, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbmodel as W, wbfit as F
D = F.ROOT + "/data/dynamics/"; LEV = ("C1", "C2", "C3"); KV = 4.740470463
CUT = dict(C1=(1e9, 1e9, 1e9), C2=(10.2, 27.5, 1.93), C3=(5.1, 21.0, 1.32))                 # T7, TO, R: 99th and 90th percentiles of the null trials
LAW = dict(std=(5.03, 2.28, 0), short=(4.6, 2.0, 0), wide=(5.6, 1.7, 0), twin=(5.03, 2.28, 1.5), lowq=(5.03, 2.28, -1.0))      # log10 P/day mean and sd, slope of the mass-ratio law
def ok(d, lev): a, b, r = CUT[lev]; return (d.T7 <= a) & (d.TO <= b) & (d.R <= r)
def inj(): d = pd.read_parquet(D + "epinj.parquet"); d = d[d.q > 0].reset_index(drop=True); d["dva"], d["dvd"] = KV * d.dpa / d.plx, KV * d.dpd / d.plx; d["bin"] = np.digitize(d.lg, F.GB) - 1; return d
def weight(d, law): m, s, g = LAW[law]; w = np.exp(-.5 * ((d.lp - m) / s) ** 2 + .5 * ((d.lp - 5.03) / 2.28) ** 2) * 2.28 / s * (d.q ** g if g >= 0 else np.maximum(d.q, .05) ** g); return (w / (d.q ** g).mean()).values
def survival(d, law="std"):
    """Per level and bin: probability that a star has a companion inside the search domain and that it survives, per unit occurrence over the whole law."""
    w = weight(d, law) * d.frac.values; h = d.groupby("bin").size(); return np.array([[(w * (ok(d, l) & (d.ruwe < 1.4)) * (d.bin == b)).sum() / h[b] for b in range(5)] for l in LEV])
def _t(a):
    lev, b, law, n, be = a; d = inj(); d = d[(d.bin == b) & ok(d, lev) & (d.ruwe < 1.4)]; rng = np.random.default_rng([7, b, LEV.index(lev)]); w = weight(d, law); d = d.iloc[rng.choice(len(d), n, p=w / w.sum())]
    M = (d.m + d.mo).values; v = np.where(rng.random(n)[:, None] < .15, W.orb(rng, n, 0., be, F.EC), W.orb(rng, n, 2.0, be)) * np.sqrt((d.mt + d.mo).values / M)[:, None]; vc = 29.7846918 * np.sqrt(M / d.s.values); k = np.c_[d.dva, d.dvd] / vc[:, None]; T = np.empty((len(F.GAM), 4, len(F.XB) - 1, len(F.PB) - 1), np.float32)
    for g, ga in enumerate(F.GAM):
        for c in range(4): T[g, c] = F.h2(v * np.sqrt(ga) + k, 1., F.SM[c], rng)
    return T
def build(law="std", nproc=5, n=250000, levs=LEV, beta=None):
    beta = F.BETA if beta is None else beta
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(nproc) as p: T = p.map(_t, [(l, b, law, n, beta[b]) for l in levs for b in range(5)], 1)
    return np.array(T).reshape(len(levs), 5, *T[0].shape)
if __name__ == "__main__":
    t = time.time(); d = inj(); print("rows per bin", d.groupby("bin").size().tolist()); S = {l: survival(d, l) for l in LAW}
    for l in LAW: print(l, S[l].round(3).tolist())
    np.savez(D + "wbtt_inj.npz", T=build(nproc=int(sys.argv[1])), S=S["std"]); print("%.0fs" % (time.time() - t))
