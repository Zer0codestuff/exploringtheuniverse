"""B3 check with spectroscopic populations: Carretta+ 2009 (Na), Meszaros+ 2020 (N, Al; APOGEE). First generation: [Na/Fe] < 5th percentile of the cluster + 0.3 (Carretta's rule); APOGEE: two-Gaussian split of [N/Fe] ([Al/Fe] when N is missing), rank within the cluster."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C
from scipy.spatial import cKDTree
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f, errors="ignore") if l.strip() and l[0] != "#"]; d = pd.DataFrame(L[3:], columns=[x.strip() for x in L[0]]); return d.apply(lambda s: pd.to_numeric(s.str.strip(), errors="coerce") if pd.to_numeric(s.str.strip(), errors="coerce").notna().any() else s.str.strip())
a = tsv("data/clusters/abund/car117.tsv"); b = tsv("data/clusters/abund/car139.tsv"); ca = pd.concat([a, b]); ca = ca.rename(columns={"_RAJ2000": "ra", "_DEJ2000": "dec"}); me = tsv("data/clusters/abund/mes.tsv").rename(columns={"_RA": "ra", "_DE": "dec"})
h = me.Name.str[2:]; ok = h.str.len() >= 16; me["ra"] = np.where(ok, 15 * (pd.to_numeric(h.str[:2], errors="coerce") + pd.to_numeric(h.str[2:4], errors="coerce") / 60 + pd.to_numeric(h.str[4:8], errors="coerce") / 360000), np.nan); sg = np.where(h.str[8] == "-", -1, 1); me["dec"] = sg * (pd.to_numeric(h.str[9:11], errors="coerce") + pd.to_numeric(h.str[11:13], errors="coerce") / 60 + pd.to_numeric(h.str[13:16], errors="coerce") / 36000)
m = pd.read_parquet("data/clusters/stars.parquet"); m = m[m.mem & (m.phot_g_mean_mag < 16.05)]; X = lambda r, d: np.c_[np.cos(np.radians(r)) * np.cos(np.radians(d)), np.sin(np.radians(r)) * np.cos(np.radians(d)), np.sin(np.radians(d))]; f = np.cos(np.radians(m.dec)); T = cKDTree(X(m.ra - 17.5 * m.pmra / 3.6e6 / f, m.dec - 17.5 * m.pmdec / 3.6e6))
O = []
for nm, d in (("Carretta", ca), ("APOGEE", me)):
    d = d.dropna(subset=["ra", "dec"]).copy(); s, i = T.query(X(d.ra, d.dec)); d["sep"] = s * 206265; k = d.sep < 1.2; d = d[k].assign(source_id=m.source_id.values[i[k]], cl=m.cluster.values[i[k]]); d["cat"] = nm; print(nm, "matched", len(d), d.cl.nunique(), "clusters")
    if nm == "Carretta": d["q"] = d["[Na/Fe]"]; d = d[d.q.notna()]; d["g1"] = d.q < d.groupby("cl").q.transform(lambda v: np.percentile(v, 5)) + .3
    else:
        N = d["[N/Fe]"].where(d.limitN == 1); A = d["[Al/Fe]"].where(d.limitAl == 1); d["q"] = N; d["al"] = A; zz = lambda v: v.rank(pct=True); d["q"] = pd.concat([d.groupby("cl").q.transform(zz), d.groupby("cl")["al"].transform(zz)], axis=1).mean(axis=1); d = d[d.q.notna()]; d["g1"] = d.q < .4
    d["rk"] = d.groupby("cl").q.rank(pct=True); O.append(d[["source_id", "cl", "cat", "q", "rk", "g1"]])
o = pd.concat(O); o.to_parquet("data/clusters/b3spec.parquet"); c, _ = C.load(); rng = np.random.default_rng(5); ph = pd.read_parquet("data/clusters/b3pop.parquet").set_index("source_id")
t = o.join(ph[["rk", "p1"]].rename(columns=dict(rk="rkphot")), on="source_id"); print("check of the photometric split against spectroscopy: rank correlation", t.groupby("cat").apply(lambda x: x.rk.corr(x.rkphot, method="spearman")).round(2).to_dict())
o = o.sort_values("cat").drop_duplicates("source_id", keep="last")
for nm in ("Carretta", "APOGEE", "both"):
    q = c.merge(o if nm == "both" else o[o["cat"] == nm], on="source_id"); D = q[q.kind == "data"]; print("==", nm, "searched", len(D), "binaries", D.det.sum()); print(D[D.det][["source_id", "cluster", "P", "rrh", "q", "rk", "g1", "cat"]].round(2).to_string()) if nm == "both" else None; x, y = C.rate(q[q.g1]), C.rate(q[~q.g1]); C.show("first", x); C.show("second", y); print("ratio %.2f (%.2f to %.2f)" % C.ratio(x, y) if y[0] else "ratio > %.2f" % C.ratio(x, y)[1])
