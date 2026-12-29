"""Round 11, POST HOC. Empirical null: the tube of each cluster at 60 fake places (same distance and Galactic latitude, other longitude, same velocity in the local frame out/along/up), counted in the real catalogue, plus an EVEN artificial tail seen with errors of the centre in six coordinates. usage: ocnull.py CLUSTER..."""
import sys, json; sys.path[:0] = ["programs/clusters/src", "."]; import occ, ocsky as S, ocnb as B, ocinj as I, ocopen as Z, numpy as np, pandas as pd
O = "data/clusters/r12/null/"; import os; os.makedirs(O, exist_ok=True); D0 = occ.catalogue(); KEEP = "x y z vx vy vz".split()
class At(occ.Cluster):
    """tube of cluster n at any place c, velocity v; only stars that pass the cuts"""
    def __init__(s, d, T, c, v, a=50, b=200):
        X = d[["x", "y", "z"]].values - c; r2 = (X**2).sum(1); k = (r2 > a * a) & (r2 < b * b); s.c, s.v, s.A, s.T = c, v, occ.axes(c, v), T; s.d = d[k].reset_index(drop=True); s.X = X[k] @ s.A.T; s.U = (s.d[["vx", "vy", "vz"]].values - v) @ s.A.T; s.R = np.sqrt(r2[k]); s.tubevals()
def boot(d, n):
    """errors of place (pc) and velocity (km/s) of the centre from bootstrap of the core stars; floor for common errors: 0.3 km/s along the line of sight, 0.5 percent in distance"""
    c, v, k = occ.center(d, n); X = d[["x", "y", "z"]].values; j = np.flatnonzero(((X - c)**2).sum(1) < 100); x, u = X[j].astype("f8"), d[["vx", "vy", "vz"]].values[j].astype("f8"); g = (((u - v)**2).sum(1) < 6.25) & (d.radial_velocity_error.values[j] < 2) & (((x - c)**2).sum(1) < 64); x, u = x[g], u[g]; r = np.random.default_rng(1); m = [(np.median(x[i], 0), np.median(u[i], 0)) for i in (r.integers(0, len(x), len(x)) for _ in range(200))]; return c, v, np.std([a for a, b in m], 0), np.std([b for a, b in m], 0)
H = pd.read_parquet("data/clusters/r12/hr24.parquet"); H = H[H.dist50 < 650].reset_index(drop=True); HP = np.array([B.now(l=h.GLON, b=h.GLAT, d=h.dist50, pmra=h.pmRA, pmdec=h.pmDE, rv=h.RV if np.isfinite(h.RV) else 0.)[0] for h in H.itertuples()]); from scipy.spatial import cKDTree; HT = cKDTree(HP)
def known(x, own): """stars within 20 pc of any other cluster or moving group of Hunt and Reffert"""; dd, i = HT.query(x, k=2, distance_upper_bound=20.); nm = np.append(H.Name.values, ""); return ((np.isfinite(dd)) & (nm[i] != own)).any(1)
def two(s, base, own):
    """counts and field: main; without stars near known clusters; volume cut (1 mag brighter, speed error < 2 km/s, distance error < 1 percent)"""
    m = ~known(s.d[["x", "y", "z"]].values, own); o = {}
    for nm, k in (("main", base), ("mask", base & m), ("volume", base & m & (s.d.MG.values < s.ml - 1) & (s.d.radial_velocity_error.values < 2) & (s.d.ed.values < .01 * s.d.dist.values))): F = s.field(k); o[nm] = dict(N=[int(q) for q in s.count(None, opened=True, mask=k)], F=[float(F[1][0]), float(F[-1][0])], disp=[float(F[1][2]), float(F[-1][2])])
    return o
for n in sys.argv[1:]:
    rng = np.random.default_rng(sum(map(ord, n))); ml = Z.ML[n]; c, v, ec, ev = boot(D0, n); T = occ.tube(n, "newton", "c"); d = D0[(D0.MG < ml) & (D0.G < 15.5) & (D0.radial_velocity_error < 8)]; s = At(D0[(np.abs(D0[["x", "y", "z"]].values - c) < 60).all(1)], T, c, v, 0, 60)
    f = I.fakes(s, n, "newton", "c", D0); far = f.d.G.values < 15.5; tr = (f.d.R0 > 50) & (f.d.R0 < 200) & (f.d.MG < ml) & far; comp = [I.comp(n, nm, 8.)[0] for nm in ("lead", "trail")]; ib = np.clip(np.digitize(f.d.G, I.GB) - 1, 0, 5); pc = np.where(f.d.true > 0, comp[0][ib], comp[1][ib]); C = [float(np.average(pc[tr & (f.d.true == q)])) for q in (1, -1)]; tot = tr.sum() / 4
    A = occ.axes(c, v); vl = A @ v; h = c - B.SX; dist = np.linalg.norm(h); b = np.arcsin(h[2] / dist); los = h / dist; W = T["H"](np.linspace(-190, 190, 20)) @ T["W"]; yy = np.linspace(-190, 190, 20); L = []; tries = 0
    while len(L) < 60 and tries < 400:
        tries += 1; l = rng.uniform(0, 2 * np.pi); cc = B.SX + dist * np.array([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)])
        if dist < 100: sb = rng.uniform(-1, 1); cb = np.sqrt(1 - sb * sb); cc = B.SX + 150 * np.array([cb * np.cos(l), cb * np.sin(l), sb])        # Hyades, Coma Ber: too near to be turned away from themselves; 150 pc in any direction
        if np.linalg.norm(cc - c) < 100: continue
        A1 = occ.axes(cc, np.array([0., 1, 0]) * 220); tail = np.stack([W[:, 0], yy, W[:, 1]], 1) @ A1 + cc; dt = np.linalg.norm(tail - B.SX, axis=1)
        if dt.max() > 590: continue
        s1 = At(d, T, cc, vl @ A1); s1.ml = ml; q2 = two(s1, s1.sp < 9.21, '')
        dc = rng.normal(0, 1, 3) * ec + los * rng.normal() * .005 * dist; dv = rng.normal(0, 1, 3) * ev + los * rng.normal() * .3; X0, U0 = f.X.copy(), f.U.copy(); f.X = X0 - A @ dc; f.U = U0 - A @ dv; f.R = np.linalg.norm(f.X, axis=1); f.tubevals(); g = far & (f.d.MG.values < ml) & (f.R > 50) & (f.R < 200) & (f.sp < 9.21) & (f.vel() < 11.34); sd = np.where(f.X[:, 1] > 0, 1, -1); w = np.where(f.d.true > 0, .5 / max(1, (tr & (f.d.true > 0)).sum()), .5 / max(1, (tr & (f.d.true < 0)).sum())) * tot; e = [float((w * pc)[g & (sd == q)].sum()) for q in (1, -1)]; f.X, f.U = X0, U0
        L.append(dict(l=float(np.degrees(l)), **q2, inj=e, dD=float(dt[yy > 50].mean() - dt[yy < -50].mean())))
    r0 = At(d, T, c, v); r0.ml = ml; real = two(r0, r0.sp < 9.21, B.CL[n][0]); X0 = T['H'](yy) @ T['W']; dt = np.linalg.norm(np.stack([X0[:, 0], yy, X0[:, 1]], 1) @ A + c - B.SX, axis=1)
    R = dict(real=real, dD=float(dt[yy > 50].mean() - dt[yy < -50].mean()), C=C, ec=ec.tolist(), ev=ev.tolist(), tot=float(tot), fakes=L); json.dump(R, open(O + n + ".tmp", "w")); os.replace(O + n + ".tmp", O + n + ".json"); N, F, E = [np.array([q['mask'][x] for q in L]) for x in 'NF'] + [np.array([q['inj'] for q in L])]
    print(n, "REAL", {a: (b["N"], np.round(b["F"], 1).tolist()) for a, b in real.items()}); print("%-12s centre errors %s pc %s km/s | %d fakes: found %.1f %.1f, expected field %.1f %.1f, chi2 per number %.2f, largest %d | even tail %.1f per side seen as %.1f %.1f, spread of ln from the centres %.2f" % (n, np.round(ec, 1), np.round(ev, 2), len(L), *N.mean(0), *F.mean(0), ((N - F)**2 / np.maximum(F, 1)).mean(), N.max(), tot / 2, *E.mean(0), np.std(np.log(E[:, 0] / E[:, 1]))), flush=True)
