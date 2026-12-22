"""Selection function of the 100 pc dark-companion census: Keplerian companions injected on the scan geometry, parallax and noise of real FGK dwarfs of the sample (M_G 3 to 8.2), then the same cuts and the same orbit fit as for the real stars.
kinds: bh 3-30 Msun dark (log), ns 1.2-2.5 dark, wd 0.45-1.37 dark, ms one luminous star, tr close pair of luminous stars. dcmock.py NPROC N -> data/dynamics/vol/dcmock.parquet"""
import sys, glob, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bhwide as B, bhmock as K, mlr
from bhwide import C, fit
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/vol/"; LG = lambda m: np.interp(m, *(lambda g: (mlr.mass(g)[::-1], g[::-1]))(np.linspace(1, 16, 600)))


def fgk():
    s = pd.read_parquet(D + "sum.parquet"); v = pd.concat(pd.read_parquet(f) for f in glob.glob(D + "vol_*_*.parquet")).drop_duplicates("source_id"); s = s.merge(v[["source_id", "ra", "dec", "bp_rp", "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "parallax_error", "radial_velocity", "rv_nb_transits"]], on="source_id"); s["MG"] = s.raw_g_mean_mag + 5 * np.log10(s.parallax / 100); x = [.3, .6, .8, 1., 1.3, 1.7, 2.1]; y = [2.2, 3.5, 4.9, 5.8, 7., 8., 9.]; s["ms"] = np.abs(s.MG - np.interp(s.bp_rp, x, y)) < 1.2; s = s[s.MG.between(3, 8.2) & (s.MG > np.interp(s.bp_rp.fillna(1.), x, y) - 1.5) & (s.n >= 25)].copy(); s["M1"] = mlr.mass(s.MG.values); return s


def one(z):
    sid, kind, plx, G, M1, jit, seed = z; g = np.random.default_rng(seed)
    try:
        if kind == "bh": M2 = np.exp(g.uniform(np.log(3), np.log(30))); l = 0.
        elif kind == "ns": M2 = g.uniform(1.2, 2.5); l = 0.
        elif kind == "wd": M2 = g.uniform(.45, 1.37); l = 0.
        elif kind == "ms": M2 = M1 * g.uniform(.1, 1); l = 10 ** (-.4 * (LG(M2) - LG(M1)))
        else: q = np.sort(M1 * g.uniform(.1, 1, 2)); M2 = q.sum(); l = sum(10 ** (-.4 * (LG(m) - LG(M1))) for m in q)
        P = np.exp(g.uniform(np.log(2.5), np.log(100))); e = min(np.sqrt(g.uniform(0, .81)), .9); M = M1 + M2; a = M ** (1 / 3) * P ** (2 / 3) * (M2 / M - l / (1 + l)); o = dict(M1=M1, M2=M2, Fl=l, P0=P, e0=e, a0=a, ph0=g.uniform(0, 2 * np.pi), ci=g.uniform(-1, 1), om=g.uniform(0, 2 * np.pi), Om=g.uniform(0, 2 * np.pi), A0=a / P ** (2 / 3))
        b = C.load(sid); t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values); X = fit.design(b, 1); b = b.copy(); b["w"] = K.signal(o, t, s, c, plx) + plx * X[:, 2] + np.hypot(b.s.values, jit) * g.standard_normal(len(t)); f1, f7, f9 = [fit.linear(b, k) for k in (1, 2, 3)]; A9 = np.hypot(f9["p"]["accra"], f9["p"]["accdec"])
        f = dict(source_id=sid, kind=kind, plx=plx, G=G, seed=seed, **o, plx5=f1["p"]["plx"], eplx5=f1["err"]["plx"], sg=f7["lnL"] - f1["lnL"], aau=A9 / f1["p"]["plx"]); f["in_sample"] = f["plx5"] > 10 and f["plx5"] > 10 * f["eplx5"]; f["ext"] = not f["in_sample"] and f["plx5"] + 3 * f["eplx5"] > 10; f["sel"] = f["sg"] > 15 and (f["in_sample"] and f["aau"] > .02 or f["ext"])
        if f["sel"]: f.update({k: v for k, v in B.prof(t, s, c, b.w.values, b.s.values, X, G, f["plx5"]).items()})
        return f
    except Exception as x: return dict(source_id=sid, kind=kind, err=repr(x)[:80])


if __name__ == "__main__":
    s = fgk(); g = np.random.default_rng(11); print(len(s), "FGK dwarfs", flush=True); q = s[(s.sg < 8)]; J = q.j5.values; o = np.argsort(q.raw_g_mean_mag.values); qg = q.raw_g_mean_mag.values[o]; J = J[o]; N = int(sys.argv[2]); Z = []; t0 = time.time()
    for k in ("bh", "ns", "wd", "ms", "tr"):
        for r in s.sample(N, random_state=int(g.integers(1 << 30)), replace=True).itertuples(): i = np.searchsorted(qg, r.raw_g_mean_mag); Z.append((int(r.source_id), k, r.parallax, r.raw_g_mean_mag, r.M1, float(J[np.clip(i + g.integers(-300, 301), 0, len(J) - 1)]), int(g.integers(1 << 40))))
    g.shuffle(Z); R = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for i, u in enumerate(ex.map(one, Z, chunksize=8)):
            R.append(u)
            if i % 1000 == 999: pd.DataFrame(R).to_parquet(D + "dcmock.parquet"); print(i + 1, "%.0fs" % (time.time() - t0), flush=True)
    pd.DataFrame(R).to_parquet(D + "dcmock.parquet"); print("done", len(R), "%.0fs" % (time.time() - t0))
