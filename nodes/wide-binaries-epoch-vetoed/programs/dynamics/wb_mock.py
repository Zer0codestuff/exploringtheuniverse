"""Blind-challenge universes: synthetic pairs with the real sample's s, masses, distances and noise. Usage: wb_mock.py CASE SEED [nmax per bin]
Cases: newton, newton_triples, mond, mond_triples, newton_flyby, mond_hard, newton_hard (hard = 40% triples of a different period/mass-ratio law, eccentricity slope rising with s, flybys)."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbmodel as W, wbfit as F
C = "data/dynamics/wb_cat.parquet"
def sample():
    c = pd.read_parquet(C); return c[c.ms1 & c.ms2 & c.iso & c.iso_faint & ~c.rp3 & (c.sig < .2) & (c.ruwe1 < 1.25) & (c.ruwe2 < 1.25) & (c.phot_g_mean_mag1 < 16) & (c.phot_g_mean_mag2 < 16)].reset_index(drop=True)
def boost(lg, on):               # MOND-like gravity boost with the Galactic external field: 1 at high g, 1.40 below 1e-10
    return np.where(on, 1 + .40 / (1 + 10 ** (2.2 * (lg + 9.55))), 1.0)
def make(c, case, rng):
    n = len(c); hard = case.endswith("hard"); u = rng.uniform(0, 1, (n, 5)); al = np.clip(.6 + .7 * (np.log10(c.s.values) - 2.5), 0, 1.6) if hard else np.full(n, 1.0); u[:, 0] = W.edist(rng, n, al); v = W.orbits(u)
    v *= np.sqrt(boost(c.lg.values, case.startswith("mond")))[:, None]; f = .4 if hard else (.3 if "triples" in case else 0); drop = np.zeros(n, bool)
    if f:
        w, k, ok = W.triples(rng, v, c.M1.values, c.M2.values, c.s.values, 1000 / c.plx.values, .05, logP=(4.6, 2.0) if hard else (5.03, 2.28), qmin=.05); t = rng.random(n) < f; v = np.where((t & ok)[:, None], w, v); drop = t & ok & ~k
    if "flyby" in case or hard: z = rng.random(n) < np.where(c.lg < -10, .04, .005); r = 5 * np.sqrt(rng.random(n)); a = rng.uniform(0, 2 * np.pi, n); v = np.where(z[:, None], np.c_[r * np.cos(a), r * np.sin(a)], v)
    v = v + rng.standard_normal((n, 2)) * c.sig.values[:, None]; x = np.hypot(*v.T); k = (x < 5) & ~drop; return x[k], np.degrees(np.arctan2(np.abs(v[:, 1]), np.abs(v[:, 0])))[k], c.sig.values[k], c.lg.values[k]
def ttmpl(c, seed=6, thr=.05, **kw): return [F.triples(*(c[k].values[m] for k in ("s", "M1", "M2")), 1000 / c.plx.values[m], thr, seed=seed, **kw)[0] for m in ((c.lg >= a) & (c.lg < b) for a, b in zip(F.GB[:-1], F.GB[1:]))]
def analyse(x, psi, sig, lg, TB, TT, fc=(.01, .003, .001, .001, .001), xmax=5.0):
    return [F.fit_bin(x[m], psi[m], sig[m], TB, TT[i], fc[i], xmax=xmax) for i, m in enumerate((lg >= a) & (lg < b) for a, b in zip(F.GB[:-1], F.GB[1:]))]
def show(tag, R):
    c = R[-1]; print(tag, " | ".join("%.2f(+%.2f-%.2f) a%.1f f%.2f n%d" % (r["gamma"], r["hi"] - r["gamma"], r["gamma"] - r["lo"], r["alpha"], r["f3"], r["n"]) for r in R), "| ratio low/control %.3f" % (R[0]["gamma"] / c["gamma"]), flush=True)
if __name__ == "__main__":
    import time; cases, seeds = sys.argv[1].split(","), [int(x) for x in sys.argv[2].split(",")]; c = sample(); TB = F.binaries(); f = "data/dynamics/wbtt_mock.npy"
    if os.path.exists(f): TT = np.load(f)
    else: TT = np.array(ttmpl(c)); np.save(f, TT)
    t0 = time.time(); o = []
    for case in cases:
        for sd in seeds:
            if time.time() - t0 > 80: break
            R = analyse(*make(c, case, np.random.default_rng([sd, len(case)])), TB, TT); o += [dict(case=case, seed=sd, bin=i, **{k: r[k] for k in ("gamma", "lo", "hi", "alpha", "f3", "n")}, truth=float(np.average(boost(c.lg[(c.lg >= F.GB[i]) & (c.lg < F.GB[i + 1])].values, case.startswith("mond"))))) for i, r in enumerate(R)]
    pd.DataFrame(o).to_parquet(f"data/dynamics/mock_{cases[0]}_{seeds[0]}.parquet"); print(cases, len(o) // 5, "universes", "%.0fs" % (time.time() - t0), flush=True)
