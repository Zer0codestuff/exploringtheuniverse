"""Oldest open clusters: literature ages of Cantat-Gaudin+ 2020; pooled ratio above 3, 4, 5, 6 Gyr"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocfit as Q, ocstep as S
t = pd.read_csv("data/clusters/oc/cg20.tsv", sep="\t", comment="#").iloc[2:]; t.columns = [c.strip() for c in t.columns]; t["Cluster"] = t.Cluster.str.strip(); a = 10 ** (pd.to_numeric(t.AgeNN, errors="coerce") - 9); a.index = t.Cluster; o, g, rf = S.tables(); o["cg"] = o.name.map(a[~a.index.duplicated()]); print("matched", o.cg.notna().sum())
for lo in (1, 2, 3, 4, 5, 6): z = o[o.cg > lo]; print(f"age > {lo} Gyr: {z.ID.nunique()} clusters, stars {z.n.sum()}, pairs {z.kc.sum()}, expected at the field rate {(z.kf/z.ef*z.ec).sum():.0f}: ratio %.2f (95%% %.2f to %.2f)" % (lambda c: (c[0], c[3], c[4]))(Q.comb(z)))
z = o[o.cg > 4]; print(z[["name", "cls", "cg", "n", "kc", "ec", "kf", "ef", "mass", "mini"]].round(1).to_string())
