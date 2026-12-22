import os, sys; os.environ["NUMBA_NUM_THREADS"] = "3"; H = "nodes/lmc-hypervelocity-stars-from-disc"; sys.path.insert(0, H + "/lib"); import numpy as np, pandas as pd, lmcsim as L, model as M, direct as X
P = lambda *a: print(*a, flush=True); g = np.random.default_rng(8); st = M.sample(); runs = M.Runs(st, M.dust()); F = {k: st[st.field == k] for k in ("lmc", "mir")}
C3 = {"Gaia": {}, "HST + velocities": dict(cen=(80.05, -69.30), pm=(1.891, .328)), "HST": dict(cen=(78.76, -69.19), pm=(1.910, .229))}; V = {k: X.vectors(d) for k, d in F.items()}; S = {k: X.smcdist(v[0]) for k, v in V.items()}
def phis(c, k, lo=5): th, v, p = c.angles(*V[k]); q = X.cut(th, v, S[k]) & (th > lo); return np.abs(p[q]), th[q], v[q]
for n, kw in C3.items():
    c = X.Centre(**kw); a, b = phis(c, "lmc"), phis(c, "mir"); ep = F["lmc"].ep.values; h, pm = X.freeflight(c, ep, g); th, v, p = c.angles(h, pm); q = X.cut(th, v, X.smcdist(h)); ff = np.abs(p[q]); h0, pm0 = X.freeflight(c, np.array([0.]), g); t0, v0, p0 = c.angles(h0, pm0); q0 = X.cut(t0, v0, X.smcdist(h0))
    s = L.Sim(**kw); d, _ = runs(s, "centre", 150, 800, 600000, g, pw=-3.); y = X.vectors(d); t1, v1, p1 = c.angles(*y); q1 = X.cut(t1, v1, X.smcdist(y[0])) & (d.bp_rp.values < .03) & (d.G.values < 19.5); gr = np.abs(p1[q1])
    e = d.assign(ml=d.ml0, mb=d.mb0); y2 = X.vectors(e); t2, v2, p2 = c.angles(*y2); q2 = X.cut(t2, v2, X.smcdist(y2[0]))
    P("==", n, "| no errors: |phi| at th 8 to 12 deg, median and 90%%: free flight (depth only) %.1f %.1f, with gravity %.1f %.1f" % (*np.percentile(np.abs(p0[q0 & (np.abs(t0 - 10) < 2)]), [50, 90]), *np.percentile(np.abs(p2[q2 & (np.abs(t2 - 10) < 2)]), [50, 90])))
    H_ = lambda z, B=X.WIDE: np.histogram(z, B)[0]; P("  bins", X.WIDE.tolist()); P("  LMC   ", H_(a[0]).tolist()); P("  mirror", H_(b[0]).tolist())
    for nm, z in (("free flight", ff), ("gravity", gr)): P("  %-12s" % nm, np.round(H_(z) / len(z), 3).tolist())
    B = X.PB[:9]; ha, hb = H_(a[0], B), H_(b[0], B); tot = (ha - hb)[:6].sum(); n20 = lambda z: (z < 20).sum()
    for nm, z in (("free flight", ff), ("gravity", gr)):
        t = H_(z, B) / (z < 40).sum()
        for sh in ("any", "falling"): r = X.share(ha, hb, t, sh); k = t[:6].sum(); P("   %-12s rest %-8s centre best %.0f, 95%% < %.0f stars within 20 deg, of %.0f after the mirror: share < %.2f" % (nm, sh, r[0] * k, r[1] * k, tot, r[1] * k / tot))
