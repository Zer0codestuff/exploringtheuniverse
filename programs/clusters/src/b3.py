"""B3: first against second generation. See LOG for the pre-registration."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, gctab as gt
from scipy.spatial import cKDTree; from scipy.stats import beta
R = []
for l in open("data/clusters/stetson/all.tsv", errors="ignore"):
    if l[:1].isdigit(): R.append([x.strip() for x in l.rstrip("\n").split("\t")])
s = pd.DataFrame(R, columns="ra dec cluster Star U eU B eB V eV I eI Chi Sharp".split()); num = [x for x in s.columns if x != "cluster"]; s[num] = s[num].apply(pd.to_numeric, errors="coerce"); s["cluster"] = s.cluster.str.replace("NGC", "NGC_"); s = s.dropna(subset=["U", "B", "V", "I"]); s = s[(s.eU < .05) & (s.eB < .03) & (s.eI < .03) & (s.Sharp.abs() < 1)]
m = pd.read_parquet("data/clusters/stars.parquet"); p = pd.read_parquet("data/clusters/props.parquet").drop_duplicates("source_id").set_index("source_id"); m = m[m.mem & (m.phot_g_mean_mag < 16.05)].copy(); m["MG0"] = m.source_id.map(p.MG0); m["c0"] = m.source_id.map(p.c0); m["ebv"] = m.source_id.map(p.ebv); O = []
for n, g in m.groupby("cluster"):
    q = s[s.cluster == n]
    if len(q) < 40 or len(g) < 40: continue
    dt = -17.5; f = np.cos(np.radians(g.dec.mean())); xy = np.c_[(g.ra + dt * g.pmra / 3.6e6 / f) * f, g.dec + dt * g.pmdec / 3.6e6] * 3600; T = cKDTree(np.c_[q.ra * f, q.dec] * 3600); off = np.zeros(2)
    for _ in range(4): d, i = T.query(xy + off); k = d < 1.5; off += np.median(T.data[i[k]] - (xy + off)[k], 0)
    d, i = T.query(xy + off); g = g.assign(sep=d, **{x: q[x].values[i] for x in ("U", "B", "V", "I")}); g = g[(g.sep < .7) & ((g.V - g.phot_g_mean_mag - .02).abs() < .9)]; g["C"] = (g.U - g.B) - (g.B - g.I); g["BI"] = g.B - g.I
    # red giants: near the ridge in B-I against V, no HB, AGB partly removed by the blue side cut
    g = g[(g.MG0 < 2.6) & (g.MG0 > -2.2)]
    if len(g) < 40: continue
    r = np.ones(len(g), bool)
    # the ridge starts from the reddest side: 75th percentile in bins
    z = np.polyfit(g.V[g.c0 > .85], g.BI[g.c0 > .85], 3)
    for _ in range(12): res = g.BI - np.polyval(z, g.V); sg = 1.4826 * np.median(np.abs(res[r])); r = ((res > -1.5 * max(sg, .02)) & (res < 3 * max(sg, .02))).values; z = np.polyfit(g.V[r], g.BI[r], 3)
    res = g.BI - np.polyval(z, g.V); g = g[(res.abs() < .12)]
    if len(g) < 40: continue
    k = np.ones(len(g), bool); 
    for _ in range(8): zc = np.polyfit(g.V[k], g.C[k], 3); u = g.C - np.polyval(zc, g.V); k = (u.abs() < 3.5 * 1.4826 * u[k].abs().median()).values
    g["dC"] = u; g = g[k]; w = np.array([.35, .65]); mu = np.percentile(g.dC, [20, 70]); sd = np.full(2, g.dC.std() * .6)
    for _ in range(300): L = w * np.exp(-.5 * ((g.dC.values[:, None] - mu) / sd) ** 2) / sd; h = L / L.sum(1)[:, None]; w = h.mean(0); mu = (h * g.dC.values[:, None]).sum(0) / h.sum(0); sd = np.maximum(np.sqrt((h * (g.dC.values[:, None] - mu) ** 2).sum(0) / h.sum(0)), .008)
    g["p1"] = h[:, np.argmin(mu)]; g["f1"] = w[np.argmin(mu)]; g["sepc"] = abs(mu[1] - mu[0]) / np.sqrt((sd ** 2).mean()); g["rk"] = g.dC.rank(pct=True); O.append(g)
g = pd.concat(O); g.to_parquet("data/clusters/b3pop.parquet"); print(g.groupby("cluster").agg(n=("dC", "size"), f1=("f1", "first"), sep=("sepc", "first"), sd=("dC", "std")).round(3).to_string())
c, _ = C.load(); c = c.join(g.set_index("source_id")[["rk", "p1", "dC", "sepc", "f1"]], on="source_id"); c = c[c.rk.notna()]; D = c[c.kind == "data"].copy(); b = D[D.det]; print("searched giants with population", len(D), "binaries", len(b)); print(b[["source_id", "cluster", "phot_g_mean_mag", "rrh", "P", "A", "rk", "p1", "f1", "sepc"]].round(2).to_string())
D["rkc"] = D.groupby("cluster").rk.rank(pct=True); rng = np.random.default_rng(3); ob = D[D.det].rkc.mean(); G = [(x.rkc.values, int(x.det.sum())) for _, x in D.groupby("cluster") if x.det.sum()]; N = sum(k for _, k in G); nul = np.array([sum(rng.choice(v, k, replace=False).sum() for v, k in G) / N for _ in range(20000)]); print("test 1: mean colour rank of binaries %.3f, expected %.3f +- %.3f, p(two-sided) = %.4f" % (ob, nul.mean(), nul.std(), 2 * min((nul <= ob).mean(), (nul >= ob).mean())))
c["g1"] = np.where(c.sepc > 1.5, c.p1 > .5, c.rk < .35); x, y = C.rate(c[c.g1]), C.rate(c[~c.g1]); C.show("first generation", x); C.show("second generation", y); print("test 2: ratio first/second %.2f (%.2f to %.2f)" % C.ratio(x, y))
for lab, q in (("clean split only (p1 > .8 or < .2, sep > 1.5)", c[(c.sepc > 1.5) & ((c.p1 > .8) | (c.p1 < .2))]), ("outside half-light radius", c[c.rrh > 1]), ("inside", c[c.rrh <= 1])): x, y = C.rate(q[q.p1 > .5]), C.rate(q[q.p1 <= .5]); print(lab); C.show("   first", x); C.show("   second", y); print("   ratio %.2f (%.2f to %.2f)" % C.ratio(x, y) if y[0] else "   ratio > %.2f" % C.ratio(x, y)[1])
