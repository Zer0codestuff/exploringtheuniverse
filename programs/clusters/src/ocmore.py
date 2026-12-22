import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocrate as R, ocfit as Q
sd = R.load(); s, d = sd; m = R.tab(s, d); m = m[m.cls.isin(["dwarf", "giant"])]; f = lambda x: "%.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)" % x; c = pd.read_parquet(R.O + "clusters.parquet").set_index("ID"); o = pd.read_parquet(R.O + "ocfit.parquet")
print("controls by tangential speed relative to the cluster"); z = m[m.role == 0].copy(); z["vb"] = pd.cut(z.dv, [0, 20, 30, 40, 55, 80])
for k, g in z.groupby("vb"): R.show(str(k), R.agg(g))
z["pb"] = pd.cut(z.dplx / z.ID.map(c.Plx), [-.2, -.05, .05, .2]); [R.show("plx " + str(k), R.agg(g)) for k, g in z.groupby("pb")]
print("window 3 instead of 6 km/s"); w = m[(m.role == 0) | (m.dv < 3.2)]
def pack(m, a):
    O = []
    for (i, k), g in m.groupby(["ID", "cls"]):
        x, y = g[g.role == 1], g[g.role == 0]
        if len(x) < 8 or len(y) < 8 or (i, k) not in a.index: continue
        u, v = R.agg(x), R.agg(y); O.append(dict(ID=i, cls=k, n=len(x), kc=u[0], ec=u[2], kf=v[0], ef=v[2], fc=min(a[(i, k)], .9)))
    return pd.DataFrame(O)
fc = o.set_index(["ID", "cls"]).fc; W = s[s.role == 1].groupby("ID").W.first(); inn = w[w.role == 1].groupby(["ID", "cls"]).size() / o.set_index(["ID", "cls"]).n; f3 = (fc * (3.2 / W.reindex(fc.index.get_level_values(0)).values) ** 2 / inn).clip(upper=.9); q = pack(w, f3); print(q.n.sum(), "(loss of window not included)", f(Q.comb(q)))
print("contamination below 5 percent", f(Q.comb(o[o.fc < .05])), o[o.fc < .05].n.sum()); print("inside / outside half-number radius")
for nm, t in (("inside r50", m[(m.role == 0) | (m.sep < m.ID.map(c.r50J))]), ("outside", m[(m.role == 0) | (m.sep >= m.ID.map(c.r50J))])): a = fc * 0 + fc * (.15 if nm == "inside r50" else 1.6); print("  ", nm, f(Q.comb(pack(t, a.clip(upper=.9)))))
print("by fitted period"); 
for P in ((.3, 1.2), (1.2, 2.2), (2.2, 4.5), (4.5, 13)): op, _ = Q.oc(P=P, sd=sd); print("  ", P, f(Q.comb(op)))
print("by absolute magnitude (dwarfs)"); 
for lo, hi in ((3.2, 4), (4, 5), (5, 6), (6, 7.5)): print("  ", lo, hi, f(Q.comb(pack(m[(m.cls == "dwarf") & m.MG.between(lo, hi)], fc))))
T = "NGC_2682 NGC_188 NGC_6791 NGC_6819 NGC_7789 Trumpler_5 Berkeley_39 NGC_2243 Collinder_261 NGC_2477 NGC_6705 NGC_2099 NGC_2506 Trumpler_20 Melotte_25 NGC_2632 Melotte_22 NGC_3532 NGC_6253 NGC_1245".split(); print(o[o.name.isin(T)][["name", "cls", "n", "kc", "ec", "kf", "ef", "fc", "rho", "vesc", "mass", "age"]].round(2).to_string()); old = "NGC_2682 NGC_188 NGC_6791 NGC_6819 NGC_7789 Trumpler_5 Berkeley_39 NGC_2243 Collinder_261 NGC_6253 NGC_2506".split(); print("old rich list of the brief", f(Q.comb(o[o.name.isin(old)])), o[o.name.isin(old)].n.sum())
g, rf = Q.gc(); g["exp"] = g.ec * rf; print(g[g.exp > 1.5].sort_values("vesc")[["name", "n", "kc", "exp", "rho", "vesc", "mass", "trh"]].round(2).to_string()); x = g[g.vesc < 12]; print("globulars vesc < 12:", x.kc.sum(), x.exp.sum())
for lo, hi in ((0, 12), (12, 16), (16, 22), (22, 30), (30, 99)): x = g[g.vesc.between(lo, hi)]; print("  vesc", lo, hi, len(x), "found", x.kc.sum(), "expected %.1f" % x.exp.sum())
