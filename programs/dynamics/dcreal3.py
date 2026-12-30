"""Exact form of the real-system check: every spectroscopic binary (SB9, 4 to 40 yr, faint companion) is planted NK times on its OWN scans with its published P, e, omega and phase, a random tilt and node, and the noise recipe of dcmock.py; same cuts and fit as the census.
dcreal3.py NPROC NK [qmax] [synth|quiet|own]  -> data/dynamics/vol/dcreal3_*.parquet
synth: noise recipe of dcmock.py. quiet: orbit added to the REAL data of a quiet star of the same brightness. own: noise recipe with the extra scatter measured on the binary itself."""
import os, sys, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import dcmock as M, bhwide as B, bhmock as K
from bhwide import C, fit
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/vol/"; QG = np.linspace(.01, 1.05, 3000)


def one(z):
    r, jit, seed, host = z; g = np.random.default_rng(seed); M1, P, e = r["M1"], r["P"], min(r["e"], .95); x = r["K1"] * P ** (1 / 3) * np.sqrt(1 - e * e) / 29.785; f = QG * M1 / (M1 * (1 + QG)) ** (2 / 3)
    for _ in range(100):
        ci = g.uniform(-1, 1)
        if x / np.sqrt(1 - ci * ci) < f[-1] * r["qmax"]: break
    M2 = float(np.interp(x / np.sqrt(1 - ci * ci), f, QG * M1)); l = 10 ** (-.4 * (M.LG(M2) - M.LG(M1))); m = M1 + M2; a = m ** (1 / 3) * P ** (2 / 3) * (M2 / m - l / (1 + l)); o = dict(M1=M1, M2=M2, Fl=l, P0=P, e0=e, a0=a, ph0=r["ph"], ci=ci, om=np.radians(r["omega"]), Om=g.uniform(0, 2 * np.pi))
    b = C.load(host or int(r["source_id"])); t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values); X = fit.design(b, 1); w = K.signal(o, t, s, c, r["plx"]) + (b.w.values + (r["plx"] - r["hplx"][host]) * X[:, 2] if host else r["plx"] * X[:, 2] + np.hypot(b.s.values, jit) * g.standard_normal(len(t))); b = b.copy(); b["w"] = w; f1, f7, f9 = [fit.linear(b, k) for k in (1, 2, 3)]; aau = np.hypot(f9["p"]["accra"], f9["p"]["accdec"]) / f1["p"]["plx"]
    h = dict(source_id=int(r["source_id"]), P0=P, e0=e, M2=M2, Fl=l, sg=f7["lnL"] - f1["lnL"]); h["sel"] = bool(h["sg"] > 15 and f1["p"]["plx"] > 10 and aau > .02)
    if h["sel"]: h.update(B.prof(t, s, c, w, b.s.values, X, r["Gg"], f1["p"]["plx"]))
    return h


if __name__ == "__main__":
    import dcreal2 as R
    qm = float(sys.argv[3]) if len(sys.argv) > 3 else .6; t0 = time.time(); o = pd.read_parquet(D + "dcreal.parquet"); o["q"] = [R.m2(*z) / z[3] for z in zip(o.K1, o.P, o.e, o.M1)]; o = o[o.P.between(4, 40) & (o.q < qm) & (o.plx > 10)].copy(); T0 = pd.to_numeric(o.T0, errors="coerce"); T0 = np.where(T0 < 2e6, T0 + 2.4e6, T0); o["ph"] = np.where(np.isfinite(T0), 2 * np.pi * ((2457936.5 - T0) / 365.25 / o.P % 1), np.nan); o["omega"] = pd.to_numeric(o.omega, errors="coerce").fillna(0.); g = np.random.default_rng(3); o["ph"] = o.ph.fillna(1.); o["qmax"] = 1.
    s = M.fgk(); s = s[s.sg < 8].sort_values("raw_g_mean_mag"); mode = sys.argv[4] if len(sys.argv) > 4 else "synth"; H = s[s.source_id.map(lambda i: os.path.exists(f"{C.RAW}/{int(i)}.parquet"))]; HG, HI, HP = H.raw_g_mean_mag.values, H.source_id.values, H.parallax.values; print(mode, "quiet stars with epochs", len(H), flush=True); G, J = s.raw_g_mean_mag.values, s.j5.values; Z = [(r, float(J[np.clip(np.searchsorted(G, r["Gg"]) + g.integers(-300, 301), 0, len(J) - 1)]), int(g.integers(1 << 40)), 0) for r in o[["source_id", "Gg", "plx", "M1", "P", "e", "K1", "omega", "ph", "qmax"]].to_dict("records") for _ in range(int(sys.argv[2]))]
    if mode == "own": f = pd.read_parquet(D + "fgkfit.parquet").drop_duplicates("source_id").set_index("source_id"); Z = [(r, float(f.jit.get(r["source_id"], j)), k, 0) for r, j, k, _ in Z]
    if mode == "quiet":
        N = []
        for r, j, k, _ in Z: i = int(g.choice(np.argsort(np.abs(HG - r["Gg"]))[:25])); N.append((r | dict(hplx={int(HI[i]): float(HP[i])}), j, k, int(HI[i])))
        Z = N
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: d = pd.DataFrame(list(ex.map(one, Z, chunksize=4)))
    d["ok"] = d.sel & (d.jit < .5) & (d.e < .93) & (d.red < 2); d["meas"] = d.ok & (d.Amin / d.A > .8) & (d.A < 1.1); d.to_parquet(D + f"dcreal3_{qm:g}{"" if mode == "synth" else "_" + mode}.parquet"); p = d.groupby("source_id")[["sel", "ok", "meas"]].mean(); o = o.set_index("source_id"); print(len(o), "stars", len(d), "planted %.0fs" % (time.time() - t0))
    for lo, hi in ((4, 7), (7, 10), (10, 40), (4, 10), (4, 40)):
        k = o.index[o.P.between(lo, hi)]; print(f"P {lo} to {hi} yr, {len(k)} stars:", "; ".join(f"{n} real {int(o.loc[k, c].sum())} planted {p.loc[k, n].sum():.1f} +- {np.sqrt((p.loc[k, n] * (1 - p.loc[k, n])).sum()):.1f}" for n, c in (("sel", "sel"), ("ok", "okf"), ("meas", "meas"))))
