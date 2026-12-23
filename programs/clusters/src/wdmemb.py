"""Round 8, goal 2: membership of the candidates from the DR4 orbit solutions (motion and parallax free of the wobble)."""
import numpy as np, pandas as pd
R = "data/clusters/r8/"; x = pd.read_parquet(R + "wdopen.parquet"); c = pd.read_parquet("data/clusters/oc/clusters.parquet").set_index("ID"); C = c.reindex(x.ID.values)
x["dpm"] = np.hypot(x.pmra.values - C.pmRA.values, x.pmdec.values - C.pmDE.values); s = np.hypot(np.hypot(C.s_pmRA.values, C.s_pmDE.values) / 2**.5, np.maximum(.05, 1 / 4.74 * C.Plx.values / 2)); s = np.hypot(s, x.parallax_error.values); x["npm"] = x.dpm / s; x["npl"] = (x.parallax + .04 - C.Plx.values) / np.hypot(np.hypot(x.parallax_error, .03), .05 * C.Plx.values)
x["true"] = (x.npm < 3) & (x.npl.abs() < 3); x.to_parquet(R + "wdmemb.parquet"); low = ~x.cand
for a, l in enumerate(["< 40", "40-100", "100-300", "300-1000", "> 1000"]):
    d = x[x.ag == a]; o = [l + ": normal orbits pass %.3f (n %d)" % (d[~d.cand].true.mean(), (~d.cand).sum())]
    for u, v in ((.3, .75), (.75, 1.1), (1.1, 3)): w = d[d.dark & (d.M2 >= u) & (d.M2 < v)]; t = d[d.cand & ~d.dark & (d.M2 >= u) & (d.M2 < v)]; o.append("dark %.2f-%.2f: %d of %d pass, mean prob %.2f" % (u, v, w.true.sum(), len(w), w.Prob.mean() if len(w) else 0))
    print(" | ".join(o))
w = x[(x.ag == 2) & x.dark & (x.M2 < .75) & (x.M2 >= .3)]; print(w[["ID", "Prob", "Gm", "M1", "A", "eA", "M2", "period", "eccentricity", "dK", "pred", "npm", "npl", "logAge50"]].round(2).sort_values("M2").to_string(index=False))
