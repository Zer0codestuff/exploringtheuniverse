"""Round 8, positive control: DR4 angles against ground-based orbits (ORB6), period 0.2 to 6 yr, grades 1 to 5 and astrometric (9)."""
import sys; sys.path.insert(0, "programs/clusters/src"); import re, numpy as np, pandas as pd, align as Q
D = np.pi / 180; R = []
for l in open(Q.R + "orb6/orb6orbits.txt", errors="replace"):
    if not re.match(r"\d{6}\.\d\d[+-]\d{6}", l): continue
    try:
        ra = (int(l[0:2]) + int(l[2:4]) / 60 + float(l[4:9]) / 3600) * 15; de = (1 if l[9] == "+" else -1) * (int(l[10:12]) + int(l[12:14]) / 60 + float(l[14:18]) / 3600); P = float(l[81:92]) * {"d": 1, "y": 365.25, "h": 1 / 24, "m": 1 / 1440, "c": 36525}[l[92]]; R.append((ra, de, P, float(l[125:134]), float(l[143:151]), l[233:234], l[30:39].strip(), l[237:246].strip()))
    except (ValueError, KeyError): pass
o = pd.DataFrame(R, columns="ra de P i n grade dd ref".split()); print("ORB6 orbits", len(R), "grades", o.grade.value_counts().to_dict()); o = o[(o.P > 70) & (o.P < 2200)]
d = pd.read_parquet(Q.R + "orb.parquet"); d = Q.one(d[(d.inclination_error < 20) & (d.pos_ascending_node_error < 20)])
from scipy.spatial import cKDTree
X = lambda r, e: np.c_[np.cos(e * D) * np.cos(r * D), np.cos(e * D) * np.sin(r * D), np.sin(e * D)]
# DR4 positions are for 2017.5, ORB6 for 2000: move DR4 back
q = pd.to_numeric(d.pmra).fillna(0).values, pd.to_numeric(d.pmdec).fillna(0).values; t = cKDTree(X(d.ra.values - 17.5 * q[0] / 3.6e6 / np.cos(d.dec.values * D), d.dec.values - 17.5 * q[1] / 3.6e6)); s, j = t.query(X(o.ra.values, o.de.values)); o = o.assign(j=j, sep=s / D * 3600); o = o[o.sep < 5]; g = d.iloc[o.j.values]
o["ratio"] = g.period.values / o.P.values; w = np.abs(np.log(o.ratio)) < .1; print("matched", len(o), "same period within 10 percent", w.sum()); o, g = o[w], g[w.values]
u, v = Q.quant(o.i.values, o.n.values), Q.quant(g.inclination.values, g.pos_ascending_node.values); a = np.degrees(np.arccos(np.clip(np.abs((lambda p, q: (p * q).sum(1))(*[np.c_[np.sin(i * D) * np.cos(k * D), np.sin(i * D) * np.sin(k * D), np.cos(i * D)] for i, k in ((o.i.values, o.n.values), (g.inclination.values, g.pos_ascending_node.values))])), 0, 1)))
mu = np.array([1 / 3, 0, 0, 0]); sd = np.array([4 / 45, 4 / 15, 4 / 15, 1 / 3])**.5; p = ((u - mu) / sd * ((v - mu) / sd))
b = np.minimum(np.abs(o.i.values - g.inclination.values), 999); print("angle between the axes 16/50/84 percent", np.percentile(a, [16, 50, 84]).round(1), "| inclination difference median %.1f" % np.median(b))
for l, k in (("all", o.grade == o.grade), ("grades 1 to 3", o.grade.isin(list("123"))), ("grade 9", o.grade == "9")): k = k.values; print(l, k.sum(), "pair value A %.2f +- %.2f (perfect 3), C %.2f +- %.2f (perfect 1), axis within 15 deg %.2f" % (p[k, :3].sum(1).mean(), p[k, :3].sum(1).std() / k.sum()**.5, p[k, 3].mean(), p[k, 3].std() / k.sum()**.5, (a[k] < 15).mean()))
rg = np.random.default_rng(1); print("shuffled A %.2f C %.2f" % tuple(np.mean([[(lambda y: (y[:, :3].sum(1).mean(), y[:, 3].mean()))((u - mu) / sd * ((v[rg.permutation(len(v))] - mu) / sd))] for _ in range(300)], 0)[0]))
