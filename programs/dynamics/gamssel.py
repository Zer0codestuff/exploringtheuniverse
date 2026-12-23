"""Order 2: the same flat eccentricity distribution (0 to 0.95) for dark companions of 0.62, 1.05 and 1.30 Msun on the real scans of the GAMS stars (G < 16), fitted with my code and passed through the cuts of GAMS Table D.1: significance > 5, error of e < 0.2, parallax over error > max(15, 548 - 208 lg P), pull 2.33 sigma above the largest pull of any equal pair of dwarfs"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import gamsfit as G, gamsrv as R, lightfam as F; from gdr4 import fit; from multiprocessing import Pool; O = G.O; D = G.D
def Atr(M1): m = np.linspace(.09, M1, 80); l = 2 * 10**(-.4 * (F.absmag(m)[:, 0] - F.absmag(np.array([M1]))[0, 0])); return F.Apull(M1, 2 * m, l).max()
def one(a):
    i, P, plx, M1, seed, gr = a; g = np.random.default_rng(seed); o = []
    try:
        b = G.epo(i); t, th, w, sg = b.t.values, b.th.values, b.w.values, b.s.values; s, c = np.sin(th), np.cos(th); X = fit.design(b, 1); r = G.orb(t, s, c, w, sg, X, .05, P)
        if r["j"] > .5: return o
        S = np.hypot(sg, r["j"]) * np.sqrt(max(r["x2"], .5)); At = Atr(M1); lim = max(15, 548.03 - 208.02 * np.log10(P * 365.25))
        for m2 in (.62, 1.05, 1.3):
            for k in range(6):
                e0, ci, om, Om, ph = g.uniform(0, .95), g.uniform(-1, 1), *g.uniform(0, 2 * np.pi, 3); a0 = m2 / (m2 + M1)**(2 / 3) * plx * P**(2 / 3); TI = a0 * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci, np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci, -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci, -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci]); y = G.model(t, s, c, X, dict(P=P, e=e0, ph=ph, TI=TI, q=np.array([0, 0, plx, 0, 0]))) + S * g.standard_normal(len(t)); q = G.orb(t, s, c, y, sg, X, .05, P); SS = np.hypot(sg, q["j"]); x0 = np.r_[np.log(q["P"]), q["e"], q["ph"], q["TI"], q["q"]]
                f = lambda x: G.model(t, s, c, X, dict(P=np.exp(x[0]), e=x[1], ph=x[2], TI=x[3:7], q=x[7:])) / SS; e1 = min(max(q["e"], 2e-4), .95); x0[1] = e1; J = np.stack([(f(x0 + 1e-4 * np.eye(12)[m]) - f(x0 - 1e-4 * np.eye(12)[m])) / 2e-4 for m in range(12)], 1); C = np.linalg.pinv(J.T @ J); L = lambda x: np.array([O.semi(x[3:7]), O.semi(x[3:7]) / x[9] / np.exp(x[0])**(2 / 3)]); v0 = L(x0); GJ = np.stack([(L(x0 + h * np.eye(12)[m]) - v0) / h for m, h in enumerate(np.maximum(np.abs(x0) * 1e-5, 1e-6))], 1); sa, sA = np.sqrt(np.diag(GJ @ C @ GJ.T)); A = v0[1]; sel = dict(sig=v0[0] / sa, ee=C[1, 1]**.5, ps=x0[9] / C[9, 9]**.5); ok = sel["sig"] > 5 and sel["ee"] < .2 and sel["ps"] > lim; o.append(dict(source_id=i, group=gr, m2=m2, e0=e0, e=q["e"], P=P, A=A, sA=sA, A0=m2 / (m2 + M1)**(2 / 3), Atr=At, quality=ok, sel=ok and (A - At) > 2.33 * np.hypot(sA, .03 * A), M1=M1, m=O.m2dark(A, M1) if A < 5 else 99., **sel))
    except Exception as x: print(repr(x)[:80])
    return o
if __name__ == "__main__":
    d = G.sample(); d = d[[os.path.exists(f"data/dynamics/raw/{i}.parquet") for i in d.source_id]]; d = d[d.P > .3]; T = [(int(r.source_id), r.P, r.plx, r.M1, k, r.group) for k, r in enumerate(d.itertuples())]
    with Pool(3) as p: Q = pd.DataFrame([y for x in p.imap_unordered(one, T, chunksize=3) for y in x])
    Q.to_parquet(D + "gamssel.parquet"); print(len(T), "stars", len(Q), "injections")
    for gr in ("heavy", "ordinary"):
        for m in (.62, 1.05, 1.3): x = Q[(Q.m2 == m) & (Q.group == gr)]; y = x[x.sel]; print(gr, "scans, m2", m, "| in: mean e %.3f | quality %.2f, selected %.2f | out: true e %.3f, fitted e %.3f, median %.3f | selected share by true e 0-.2 .2-.4 .4-.6 .6-.8 .8-.95:" % (x.e0.mean(), x.quality.mean(), x.sel.mean(), y.e0.mean(), y.e.mean(), y.e.median()), x.groupby(pd.cut(x.e0, [0, .2, .4, .6, .8, .95])).sel.mean().round(2).tolist(), "| come out above 0.95 Msun: %.3f" % (y.m > .95).mean())
