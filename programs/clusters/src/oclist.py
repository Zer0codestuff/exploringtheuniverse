"""Hunt & Reffert 2024 clusters and members (VizieR J/A+A/686/A42) -> data/clusters/oc/{clusters,members}.parquet; per-cluster numbers and present half-mass density."""
import numpy as np, pandas as pd
O = "data/clusters/oc/"
def tsv(f):
    L = [l for l in open(f) if not l.startswith("#") and l.strip()]; h = L[0].rstrip("\n").split("\t"); d = pd.DataFrame([l.rstrip("\n").split("\t") for l in L[3:]], columns=h)
    for c in h: d[c] = d[c].str.strip(); x = pd.to_numeric(d[c], errors="coerce"); d[c] = x if c != "GaiaDR3" and c not in ("Name", "Type") else d[c]
    return d
if __name__ == "__main__":
    c, m = tsv(O + "clusters.tsv"), tsv(O + "members.tsv"); m["GaiaDR3"] = m.GaiaDR3.astype("int64"); c.to_parquet(O + "clusters.parquet"); m.to_parquet(O + "members.parquet"); print(len(c), len(m), c.Type.value_counts().to_dict())
    k = m[(m.Gmag < 16) & (m.Prob > .5) & (m.inrj == 1)].groupby("ID").size(); c["n16"] = c.ID.map(k).fillna(0); c["rho"] = .5 * c.MassJ / (4 / 3 * np.pi * c.r50Jpc ** 3); c["vesc"] = np.sqrt(2 * 4.30091e-3 * c.MassJ / (1.3 * c.r50Jpc)); pd.set_option("display.width", 220)
    print(c.sort_values("n16", ascending=False)[["Name", "Type", "dist50", "logAge50", "MassJ", "r50Jpc", "rJpc", "rho", "vesc", "N", "n16"]].head(90).round(2).to_string())
    for lo, hi in ((0, .1), (.1, .3), (.3, 1), (1, 3), (3, 10), (10, 30), (30, 100), (100, 1e9)): q = c[c.rho.between(lo, hi) & c.Type.isin(["o", "m"])]; print(lo, hi, "clusters", len(q), "stars", q.n16.sum(), "in clusters with 30 or more", q[q.n16 >= 30].n16.sum(), (q.n16 >= 30).sum())
