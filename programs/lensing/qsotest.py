"""Can the two points of a pair be told apart in brightness? Synthetic windows with the real scan angles, noise and geometry of a source: truth lens (both follow the measured total), half (only A varies), indep (two independent damped random walks); output ratio scatter and slopes as measured."""
import sys; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, qsoscene as V, qsoimg as Q
o = pd.read_pickle("data/lensing/qso/scene.pkl"); d = pd.read_csv("data/lensing/qso/img.csv").set_index("source_id"); sid = int(sys.argv[1]); N = int(sys.argv[2]); i = d.loc[sid]; a = np.radians(i.pa); E, Nn = i.sep * np.sin(a), i.sep * np.cos(a); q0, s = V.report(sid, E, Nn, i.f); rg = np.random.default_rng(7); q = s.q; dat = Q.read(sid)
print("real: ratio scatter %.3f (error %.3f), chi2 %.2f, rms A %.3f B %.3f, corr %.2f" % (q0["rmsR"], q0["errR"], q0["chiR"], q0["rmsA"], q0["rmsB"], np.corrcoef(np.log(s.lc.F1), np.log(s.lc.F2))[0, 1]))
tot = s.x[:, 0] + s.x[:, 1]; med = np.median(tot[s.ok]); tot = np.where(s.ok, np.clip(tot, .3 * med, 3 * med), med); f = q0["share"]; P = []
for v in (s.p[:4], s.p[4:8]): P.append(q.at(q.T, q.X - s.pos(v)[q.tr][:, None]))
bg = np.median(np.sort(q.Y, 1)[:, :3], axis=1)[:, None]; t = s.t; od = np.argsort(t)
def drw(sg, tau=1.9):
    x = np.empty(len(t)); y = rg.normal(); u = t[od]
    for k in range(len(u)): r = np.exp(-(u[k] - u[k - 1]) / tau) if k else 1; y = r * y + np.sqrt(1 - r * r) * rg.normal(); x[od[k]] = y
    return np.exp(sg * x)
sg = np.std(np.log(tot[s.ok] / med)); rd = Q.read
for mode in ("lens", "half", "indep"):
    R = []
    for _ in range(N):
        A, B = {"lens": lambda: ((1 - f) * tot, f * tot), "half": lambda: (np.maximum(tot - f * med, .1 * med), np.full(len(t), f * med)), "indep": lambda: ((1 - f) * med * drw(1.3 * sg), f * med * drw(1.3 * sg))}[mode]()
        jit = rg.normal(0, .3, q.nt)[q.tr][:, None]; m = bg + A[q.tr][:, None] * q.at(q.T, q.X - s.pos(s.p[:4])[q.tr][:, None] - jit) + B[q.tr][:, None] * q.at(q.T, q.X - s.pos(s.p[4:8])[q.tr][:, None] - jit); y = np.maximum(m + rg.normal(size=m.shape) * np.sqrt((m + 20 + (.03 * (m - bg)) ** 2) * s.rchi), 1)
        Q.read = lambda sid_: (y, dat[1], dat[2])
        try: z, w = V.report(sid, E, Nn, i.f)
        except Exception as e: continue
        R.append((z["rmsR"], z["chiR"], z["rmsA"], z["rmsB"], np.corrcoef(np.log(np.maximum(w.lc.F1, 1)), np.log(np.maximum(w.lc.F2, 1)))[0, 1], z["sep"], z["share"]))
    R = np.array(R); print(mode, len(R), "ratio scatter %.3f (%.3f to %.3f) chi2 %.2f (min %.2f) rmsA %.2f rmsB %.2f corr %.2f (max %.2f) sep %.1f +- %.1f share %.2f" % (*np.quantile(R[:, 0], [.5, .05, .95]), np.median(R[:, 1]), R[:, 1].min(), np.median(R[:, 2]), np.median(R[:, 3]), np.median(R[:, 4]), R[:, 4].max(), R[:, 5].mean(), R[:, 5].std(), np.median(R[:, 6]))); Q.read = rd
