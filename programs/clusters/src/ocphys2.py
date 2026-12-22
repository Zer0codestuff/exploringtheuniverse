"""Period shape of the birth model (Marks & Kroupa radius times s, untouched share f0) summed over the real globular sample; prediction per cluster."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocstep as S, b1read as B1, ocphys as P
o, g, rf = S.tables(); x = P.X[P.X <= P.XM]
for run, s, f0 in (("s10_young_22", 1.57, .09), ("s20_young_23", 1.31, .08), ("s40_young_24", 1.15, .08)):
    O, _ = B1.read(glob.glob(f"data/clusters/b1/{run}*.parquet")[0], x); e = np.minimum(P.expo(g.mini.values, 12e9, s)[0], P.XM); R = []
    for j in (0, 2, 3, 4): k = O[0, j] / O[:, j]; w = f0 + (1 - f0) * np.interp(np.log(e), np.log(x), k); R.append(1 / ((g.ec * w).sum() / g.ec.sum()))
    print(run, "field/cluster ratio all, .4-2.2, 2.2-4.5, 4.5-13 yr:", np.round(R, 1), "| birth radius at 3e5 %.2f pc, density %.1e stars/pc3" % P.expo(3e5, 12e9, s)[1:], "| M71 predicted", np.round(1.28 * (f0 + (1 - f0) * np.interp(np.log(P.expo(173780., 12e9, s)[0]), np.log(x), O[0, 0] / O[:, 0])), 2))
