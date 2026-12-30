"""Round 11, POST HOC: the same tubes without the third speed (place and motion on the sky only, as in the published lists): counts at the cluster and at 60 fake places. No artificial tail is added. usage: oc5d.py PART(0..2) or names"""
import sys, json, os; sys.path[:0] = ["programs/clusters/src", "."]; A0 = sys.argv[1:]; sys.argv = ["x"]; import ocnull as Q, occ, ocsky as S, ocnb as B, ocopen as Z, numpy as np
D0 = Q.D0; O = "data/clusters/r12/null5/"; os.makedirs(O, exist_ok=True)
def two(d, T, c, v):
    s = Q.At(d, T, c, v); m = (s.sp < 9.21) & (s.vel() < 11.34); s.d["radial_velocity_error"] = 1000.; s.tubevals(); k = (s.sp < 9.21) & (s.vel() < 9.21); m2 = k & ~Q.known(s.d[["x", "y", "z"]].values, own); return [[int((q & (s.side == z)).sum()) for z in (1, -1)] for q in (k, m, m2)]
for n in (S.NAMES[int(A0[0])::3] if A0[0].isdigit() else A0):
    ml = Z.ML[n]; own = B.CL[n][0]; c, v, _ = occ.center(D0, n); T = occ.tube(n, "newton", "c"); d = D0[(D0.MG < ml) & (D0.G < 15.5) & (D0.radial_velocity_error < 8)]; h = c - B.SX; dist = np.linalg.norm(h); b = np.arcsin(h[2] / dist); vl = occ.axes(c, v) @ v; rng = np.random.default_rng(42); real = two(d, T, c, v); own = ""; L = []; y = np.linspace(-190, 190, 20); W = T["H"](y) @ T["W"]; t = 0
    while len(L) < 60 and t < 400:
        t += 1; l = rng.uniform(0, 2 * np.pi); cb, sb, r = np.cos(b), np.sin(b), dist
        if dist < 100: sb = rng.uniform(-1, 1); cb = np.sqrt(1 - sb * sb); r = 150
        cc = B.SX + r * np.array([cb * np.cos(l), cb * np.sin(l), sb])
        if np.linalg.norm(cc - c) < 100: continue
        A1 = occ.axes(cc, np.array([0., 220, 0])); tail = np.stack([W[:, 0], y, W[:, 1]], 1) @ A1 + cc
        if np.linalg.norm(tail - B.SX, axis=1).max() > 590: continue
        L.append(two(d, T, cc, vl @ A1))
    json.dump(dict(real=real, fakes=L), open(O + n + ".tmp", "w")); os.replace(O + n + ".tmp", O + n + ".json"); a = np.array(L, float); f = lambda q: np.log((a[:, q, 0] + .5) / (a[:, q, 1] + .5)); g = a[:, 0].sum(1) > 20; print("%-12s without the speed: real %d/%d (mask %d/%d), with it %d/%d | fake places, without: mean %.0f/%.0f, ln ratio %+.2f sd %.2f (68 percent %.2f), mask sd %.2f; |ln| as large as ln 1.5 in %.0f percent, as ln 2 in %.0f percent" % (n, *real[0], *real[2], *real[1], *a[:, 0].mean(0), f(0).mean(), f(0).std(), np.diff(np.percentile(f(0), [16, 84]))[0] / 2, f(2).std(), 100 * (np.abs(f(2)) > np.log(1.5)).mean(), 100 * (np.abs(f(2)) > np.log(2)).mean()), flush=True)
