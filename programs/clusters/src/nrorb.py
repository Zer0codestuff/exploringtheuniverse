"""Kepler orbits of the 22 nitrogen-rich binaries, companion masses for a dark companion and a primary of 0.8 to 1.2 Msun, GALEX"""
import sys, glob, numpy as np, pandas as pd
sys.path[:0] = [".", "programs/clusters/src"]; import fitlib as F, bhscan as B; from scipy.optimize import brentq
q = pd.read_parquet("data/clusters/nr/bin22.parquet"); ab = pd.read_parquet("data/clusters/nr/ab_c1.parquet").set_index("source_id"); E = pd.concat([(lambda e: e[e.source_id.isin(q.source_id)])(pd.read_parquet(f)) for f in glob.glob("data/clusters/ep/c1/*.parquet")]); R = []; rng = np.random.default_rng(0)
for x in q.itertuples():
    g = E[E.source_id == x.source_id].sort_values("t"); g = g[~g.bl & ~g.mp]; t, th, fw, y, se = B.prep(g); w = 1 / se ** 2
    z = F.kfit(t, th, fw, y, w, 1 / x.D - .035, .03, [x.P, x.P * 1.3, x.P / 1.3, 2.5, 4], pmax=60.); s = np.sqrt(z["chi2"] / (len(t) - 12)); r = y - 0; S = []
    c0 = F.kfit(t, th, fw, y, w, 1 / x.D - .035, .03, [z["P"]], eccs=(0.,), pmax=60.) if False else None
    # parametric bootstrap for e, a
    b = F.base(t, th, fw, 1); 
    def model(z): e, P = z["e"], z["P"]; EE = np.array([F.ecc_E(2 * np.pi * (u / P - z["ph"]), e) for u in t]); cx, sy = np.cos(EE) - e, np.sqrt(1 - e * e) * np.sin(EE); p = z["p"]; return b @ p[:5] + np.cos(th) * (p[5] * cx + p[7] * sy) + np.sin(th) * (p[6] * cx + p[8] * sy)
    m0 = model(z)
    for k in range(12): zz = F.kfit(t, th, fw, m0 + rng.normal(0, se * s), w, 1 / x.D - .035, .03, [z["P"]], eccs=(max(z["e"], .05),), nph=8, pmax=60.); S.append((zz["P"], zz["e"], zz["a"] / max(zz["p"][2] + .035, .02)))
    S = np.array(S); a = z["a"] / (z["p"][2] + .035); f = a / z["P"] ** (2 / 3); M2 = [brentq(lambda m: m / (M1 + m) ** (2 / 3) - f, 1e-4, 1e4) for M1 in (.8, 1.2)]
    R.append(dict(source_id=x.source_id, ce=ab["[Ce/Fe]"].get(x.source_id), P=z["P"], sP=S[:, 0].std(), e=z["e"], se=S[:, 1].std(), a_au=a, sa=S[:, 2].std(), A=f, M2_08=M2[0], M2_12=M2[1], s=s, logg=ab.logg[x.source_id]))
R = pd.DataFrame(R).sort_values("ce"); R.to_parquet("data/clusters/nr/orbits22.parquet"); print(R.round(2).to_string())
