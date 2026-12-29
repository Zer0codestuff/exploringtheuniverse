"""Round 11, before the freeze: injection test. Artificial tails (stars of the N-body models, real errors of real stars, losses by missing speeds) go into the REAL catalogue at velocities 9 to 16 km/s away from the cluster, so that the real tail is never counted.
Even tails must come out even, 2 to 1 as 2 to 1. usage: ocinj.py [Glim erv]"""
import sys; sys.path[:0] = ["programs/clusters/src", "."]; import occ, ocsky as S, ocnb as B, numpy as np, pandas as pd, glob, json; from scipy.optimize import minimize
GL, ER = (float(sys.argv[1]), float(sys.argv[2])) if __name__ == "__main__" and len(sys.argv) > 2 else (15.5, 8.); SM = lambda g: np.stack([g], 1)
GB = np.array([0, 11, 13, 14, 14.5, 15, 15.6]); K = 4.740470464
P0 = {}
def comp(n, nm, er):
    """share of stars with a speed better than er, in bins of G, for one tail (ocomp.py), drawn towards the mean of all tails with the weight of 20 stars; without the stars lacking a parallax (nearly all double, their parallaxes come from the nss tables)"""
    def tab(n, nm): d = pd.read_parquet("data/clusters/r12/comp/%s_%s.parquet" % (n, nm)).drop_duplicates("source_id"); d = d[d.parallax.notna()]; i = np.digitize(d.gmag, GB) - 1; ok = (d.erv < er).values; return np.array([[ok[i == j].sum(), (i == j).sum()] for j in range(len(GB) - 1)], float)
    if er not in P0: t = sum(tab(a, b) for a in S.NAMES for b in ("lead", "trail")); P0[er] = t[:, 0] / t[:, 1]; print("share with a speed better than %g km/s, all tails, G bins" % er, GB, P0[er].round(3))
    t = tab(n, nm); return (t[:, 0] + 20 * P0[er]) / (t[:, 1] + 20), t[:, 1]
class Fake(occ.Cluster):
    """tube values of artificial stars in the frame of a real cluster"""
    def __init__(f, s, d): f.d = d; f.X = d[["X0", "X1", "X2"]].values; f.U = d[["U0", "U1", "U2"]].values; f.A = s.A; f.T = s.T; f.R = np.linalg.norm(f.X, axis=1); f.tubevals()
def fakes(s, n, law, tag, d, seed=0):
    """all model stars of a cluster as they would be measured: errors taken from real stars of the same magnitude"""
    P = occ.tube(n, law, tag)["P"]; rng = np.random.default_rng(seed); X = P[:, :3] @ s.A + s.c; r = X - B.SX; D = np.linalg.norm(r, axis=1); M = S.mg(P[:, 6]) + rng.normal(0, .3, len(P)); G = M + 5 * np.log10(D) - 5; o = np.argsort(s.d.G.values); j = o[np.clip(np.searchsorted(s.d.G.values[o], G) + rng.integers(-200, 200, len(G)), 0, len(o) - 1)]; e = s.d.iloc[j].reset_index(drop=True)
    V = P[:, 3:6] @ s.A + s.v; u = r / D[:, None]; T = V - B.SV / occ.KM; vr = (T * u).sum(1); T = T - vr[:, None] * u; plx = 1000 / D; ep = plx * (e.ed / e.dist).values; pl = plx + rng.normal(0, 1, len(D)) * ep; D1 = 1000 / pl; x1 = u * D1[:, None] + B.SX
    p = np.cross(u, [0, 0, 1.]); p /= np.linalg.norm(p, axis=1)[:, None]; q = np.cross(p, u); em = e.epm.values * D / e.dist.values; T1 = T * (D1 / D)[:, None] + (p * rng.normal(0, 1, len(D))[:, None] + q * rng.normal(0, 1, len(D))[:, None]) * em[:, None]; er = np.hypot(e.radial_velocity_error.values, 0); V1 = T1 + (vr + rng.normal(0, 1, len(D)) * er)[:, None] * u + B.SV / occ.KM
    f = pd.DataFrame(dict(MG=G - 5 * np.log10(D1) + 5, G=G, dist=D1, ed=D1 * ep / pl, epm=em, radial_velocity_error=er)); X1 = (x1 - s.c) @ s.A.T; U1 = (V1 - s.v) @ s.A.T
    for i in range(3): f["X%d" % i], f["U%d" % i], f["u" + "xyz"[i]], f["t" + "xyz"[i]] = X1[:, i], U1[:, i], u[:, i], T1[:, i]
    f["true"] = np.where(P[:, 1] > 0, 1, -1); f["R0"] = np.linalg.norm(P[:, :3], axis=1); return Fake(s, f)
def ratio(N, F, C):
    """ln(lead/trail) shared by all clusters, Poisson, free size of each; N, F, C: counts, field, completeness, arrays (clusters, 2)"""
    N, F, C = [np.atleast_2d(np.asarray(a, float)) for a in (N, F, C)]
    def nl(r):
        t = 0
        w = np.stack([np.full(len(N), np.exp(r / 2)), np.full(len(N), np.exp(-r / 2))], 1) * C; A = np.geomspace(.05, 600, 700)[:, None, None] * w[None] + F[None]; return -(N[None] * np.log(A) - A).sum(2).max(0).sum()
    g = np.linspace(-2.5, 2.5, 251); L = np.array([nl(r) for r in g]); i = L.argmin(); k = L - L[i] < .5; return g[i], (g[k].max() - g[k].min()) / 2 + .01, g, L
if __name__ == "__main__":
    d = occ.catalogue(); out = {}; rng = np.random.default_rng(5); print("limits: G %.1f, speed error %.0f km/s" % (GL, ER), flush=True)
    for n in S.NAMES:
        s = occ.Cluster(d, n, tag="c"); T, P, D, ra, de, M = S.stars(n); R = np.linalg.norm(P[:, :3], axis=1); w = (R > 50) & (R < 200); far = max(np.percentile(D[w & (P[:, 1] * q > 0)], 95) for q in (1, -1)); ML = round(GL + 5 - 5 * np.log10(far), 1); k = s.cut(ML, erv=ER) & (s.d.G.values < GL)
        f0 = s.field(k); F0 = [f0[1][0], f0[-1][0]]; Q = [q for q in s.offsets() if 8.5 < np.linalg.norm(q) < 9.5][::4]; B1 = np.array([[(k & (s.vel(q) < 11.34) & (s.side == sd)).sum() for sd in (1, -1)] for q in Q]); FQ = np.array([[(lambda z: (z[1][0], z[-1][0]))(s.field(k, about=q))] for q in Q])[:, 0]
        res = {}
        for law in ("newton", "mond"):
            f = fakes(s, n, law, "c", d); ns = {"newton": 4, "mond": 2}[law]; c = {sd: comp(n, nm, ER)[0] for sd, nm in ((1, "lead"), (-1, "trail"))}; pc = np.where(f.d.true > 0, c[1][np.clip(np.digitize(f.d.G, GB) - 1, 0, 5)], c[-1][np.clip(np.digitize(f.d.G, GB) - 1, 0, 5)]); inw = f.d.MG.values < ML; tr = (f.d.R0 > 50) & (f.d.R0 < 200) & (f.d.G - 5 * np.log10(np.linalg.norm(f.X @ s.A + s.c - B.SX, axis=1)) + 5 < ML); sel = f.cut(ML, erv=99) & (f.d.G.values < GL) & (f.vel() < 11.34)
            res[law] = {"true": [(tr & (f.d.true == q)).sum() / ns for q in (1, -1)], "seen": [(sel & (f.side == q)).sum() / ns for q in (1, -1)], "comp": [pc[sel & (f.side == q)].mean() for q in (1, -1)]}; res[law]["pool"] = [sel, f.side, pc]
        r = res["newton"]; o = {}
        for t in (1., 2.):                                    # share of stars: even, 2 to 1; the same total as in the models
            sel, side, pc = r["pool"]; tot = sum(r["seen"]); e = [r["seen"][0] / r["true"][0], r["seen"][1] / r["true"][1]]; NN = []
            for i in range(200): q = i % len(Q); tru = np.array([t, 1]) / (t + 1) * sum(r["true"]); NN.append(([rng.poisson(tru[j] * e[j] * r["comp"][j]) + B1[q][j] for j in (0, 1)], FQ[q], r["comp"]))
            o[t] = NN
        out[n] = o; print("%-12s M_G < %.1f | field at the cluster %.1f %.1f | field check at %d other speeds: found %.2f %.2f expected %.2f %.2f | model stars per side Newton true %.1f %.1f in tube %.1f %.1f speed known %.2f %.2f | Milgrom true %.1f %.1f in tube %.1f %.1f" % (n, ML, *F0, len(Q), *B1.mean(0), *FQ.mean(0), *r["true"], *r["seen"], *r["comp"], *res["mond"]["true"], *res["mond"]["seen"]), flush=True)
        for t in (1., 2.): z = [ratio(*a)[0] for a in o[t][:60]]; print("     injected ratio %g: median found %.2f, scatter of ln %.2f" % (t, np.exp(np.median(z)), np.std(z)))
    claim = ["Hyades", "Praesepe", "ComaBer", "NGC752"]
    for nm, g in (("clusters of the claim", claim), ("others", [n for n in S.NAMES if n not in claim]), ("all", S.NAMES)):
        for t in (1., 2.): z = [ratio(*[np.array([out[n][t][i][j] for n in g]) for j in range(3)])[:2] for i in range(200)]; a = np.array(z); print("%-22s injected %g: found %.2f (mean of ln), scatter of ln %.3f, own error %.3f" % (nm, t, np.exp(a[:, 0].mean()), a[:, 0].std(), a[:, 1].mean()), flush=True)
