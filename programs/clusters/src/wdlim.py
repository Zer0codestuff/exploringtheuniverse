"""Round 8, goal 2: real limits of A for two stars and for triples, star by star, from the mass-light relation of the cluster members (G)."""
import numpy as np, pandas as pd, sys
R = "data/clusters/r8/"; m = pd.read_parquet(R + "wdmem.parquet"); c = pd.read_parquet("data/clusters/oc/clusters.parquet").set_index("ID"); x = pd.read_parquet(R + "wdmemb.parquet")
m["MG"] = m.Gm - 5 * np.log10(m.dist50 / 10) - .84 * c.AV50.reindex(m.ID).values; m["ag"] = np.digitize(m.logAge50, [7.6, 8, 8.5, 9]); g = np.arange(.1, 2.6, .05); MG = {}
for a in range(5):
    d = m[(m.ag == a) & (m.Prob > .8)]; b = np.digitize(d.M1, g); v = d.MG.groupby(b).agg(["median", "size"]); v = v[(v["size"] >= 15) & (v.index > 0) & (v.index < len(g))]; MG[a] = (g[v.index - 1] + .025, v["median"].values); print("age group", a, "MG at 0.2 0.4 0.6 0.8 1.0 1.5:", np.interp([.2, .4, .6, .8, 1, 1.5], *MG[a]).round(2), "from", MG[a][0].min().round(2))
A = lambda q, S: q / (1 + q)**(2 / 3) * (1 - S * (1 + q) / (q * (1 + S))); k = np.linspace(.12, 1, 300)
def lim(a, M1):
    f = lambda M: np.interp(M, *MG[a]); S = 10**(-.4 * (f(k * M1) - f(M1))); lo = k * M1 >= MG[a][0].min(); S = np.where(lo, S, S[lo][0] * (k * M1 / (k * M1)[lo][0])**5) if lo.any() else k**5; return A(k, S).max(), A(2 * k, 2 * S).max()
L = np.array([lim(a, M) for a, M in zip(x.ag, x.M1)]); x["A2"], x["A3"] = L.T; print("limit two stars 5/50/95 percent", np.percentile(x.A2, [5, 50, 95]).round(3), "triple", np.percentile(x.A3, [5, 50, 95]).round(3)); x["cand"] = (x.A - 2 * x.eA > x.A2 * 1.03); x["dark"] = x.cand & (x.dK < x.pred / 2)
print("candidates", x.cand.groupby(x.ag).agg(["sum", "size", "mean"]).round(3).to_string()); print("above triple", (x.A - 2 * x.eA > x.A3 * 1.03).groupby(x.ag).sum().tolist()); x.to_parquet(R + "wdcand3.parquet")
