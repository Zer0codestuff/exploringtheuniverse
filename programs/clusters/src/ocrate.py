"""Rates of open cluster members and matched controls; frozen rule of round 1. Membership loss of injected binaries is part of the cluster efficiency."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); from scipy.stats import beta
O = "data/clusters/oc/"; DEX = np.log10(400 / .4)
def load(f=O + "wide_oc.parquet", ids=None):
    s = pd.concat([pd.read_parquet(x) for x in glob.glob(O + "sel/*.parquet")]); s = s[(s.cls != "x")].drop_duplicates(["source_id", "ID"]); d = pd.read_parquet(f).drop(columns="ID"); al = ((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015)
    d["det"] = ((d.T7 > 35) | ((d.To > 45) & ~al)) & (d.s2 < 2.5) & (d.A < 1.3); s["cont"] = s.area; return s, d
def tab(s, d, P=(0, 99)):
    """one row per star and cluster: k, false, exposure (field) and exposure times membership (cluster)"""
    c = pd.read_parquet(O + "clusters.parquet").set_index("ID"); d["okP"] = d.P.between(*P); x = d[d.kind == "data"].set_index("source_id"); f = d[d.kind == "flip"]; i = d[d.kind == "inj"]; m = s[s.role < 2].copy(); m = m[m.source_id.isin(x.index)]
    m["k"] = m.source_id.map(x.det & x.okP).astype(int); f = f[~f.source_id.isin(x.index[x.det])]; m["b"] = m.source_id.map((f.det & f.okP).groupby(f.source_id).mean()).fillna(0); n = i.groupby("source_id").size(); j = i[i.det & i.okP]; m["e"] = m.source_id.map(j.groupby("source_id").size()).where(~m.source_id.isin(j.source_id) | True); m["inj"] = m.source_id.map(n); m["e"] = np.where(m.inj > 0, m.e.fillna(0) / m.inj * DEX, np.nan)
    q = j.merge(m[m.role == 1][["source_id", "ID", "W", "e"]].rename(columns=dict(e="e0")), on="source_id", suffixes=("_", "")); plx = q.ID.map(c.Plx); q["dv0"] = 4.74047 / plx * np.hypot(q.dpx, q.dpy); q["in_"] = (q.dv0 < q.W) & (q.dpl.abs() < .3 * plx); w = q.groupby(["ID", "source_id"]).in_.mean(); m["keep"] = [1.0] * len(m); z = m.role == 1; m.loc[z, "keep"] = pd.MultiIndex.from_frame(m.loc[z, ["ID", "source_id"]]).map(w); return m
def agg(m, s=None):
    """k, n, exposure, false of a set of rows; stars without injections (own signal) take the mean exposure"""
    g = m[m.e.notna()]; ex = (g.e * g.keep.fillna(1)).sum() * len(m) / max(len(g), 1); return m.k.sum(), len(m), ex, m.b.sum()
def ratio(a, b): g = lambda p: p / (1 - p) * a[2] / b[2]; return (b[0] / b[2]) / (a[0] / a[2]), 1 / (lambda p: p / (1 - p) * b[2] / a[2])(beta.ppf(.975, a[0] + 1, max(b[0], 1e-9))), 1 / (lambda p: p / (1 - p) * b[2] / a[2])(beta.ppf(.025, a[0], b[0] + 1))
def show(n, r): print(f"{n:34s} stars {r[1]:6d} det {r[0]:5d} false {r[3]:6.1f} exp {r[2]:7.0f} rate {100*(r[0]-r[3])/r[2]:5.2f} +- {100*np.sqrt(max(r[0],1))/r[2]:4.2f}")
