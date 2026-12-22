"""B2 result: hard binaries found and expected for the exposure assumptions of b2orb.py. Hardness against the hottest place (central dispersion) and N = close encounters (inside 2a) in 12 Gyr."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, wideana as W
c, f = C.load(); e = pd.read_parquet("data/clusters/b2_expo.parquet").set_index("source_id"); rs = pd.read_parquet("data/clusters/wide_retro_all.parquet") if False else None
def add(d, P): a = (1.3 * P ** 2) ** (1 / 3); d = d.join(e[["n_loc", "n_orb", "n_orb84", "n_mix", "n_core", "s0m"]], on="source_id"); d["a"] = a; d["xc"] = 887.1 * .4 / (2 * a) / (.5 * np.maximum(d.sig0, d.s0m) ** 2); d["xl"] = 887.1 * .4 / (2 * a) / (.5 * d.sl ** 2); return d
D = c[c.kind == "data"]; I = c[c.kind == "inj"]; n = I.groupby("source_id").size(); I = I[I.det]; w = 3 / I.source_id.map(n).values * len(D) / D.source_id.isin(n.index).sum(); I = add(I, I.P); S = add(D[D.det], D[D.det].P); f0 = float(sys.argv[1]) if len(sys.argv) > 1 else .0814
Nn = lambda d, k: 2 * np.pi * 4.30091e-3 * 1.8 * (2 * d.a / 206265) * d[k] / (np.sqrt(6) * np.maximum(d.sl, 1)) * 1.0227 * 12000
print("field rate %.4f per dex" % f0)
for x0 in (3, 10):
    for k in ("n_loc", "n_orb", "n_orb84", "n_mix", "n_core"):
        for N0 in (.1, .3): m, q = (S.xl > x0) & (Nn(S, k) < N0), (I.xl > x0) & (Nn(I, k) < N0); mc, qc = m & (S.xc > x0), q & (I.xc > x0); print(f"x > {x0}, {k:8s} N < {N0}: found {m.sum():3d} expected {f0*w[q].sum():6.1f} | also hard at the cluster centre: found {mc.sum():3d} expected {f0*w[qc].sum():6.1f}")
