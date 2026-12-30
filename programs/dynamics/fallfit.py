"""Goal L, step 3: the estimator, one code for real, turned, moved and planted pairs (rules in LOG.md 2026-12-29 20:51).
fallfit.py nulls  : chance shares, numbers, errors, null directions, random labels. The component towards the centre goes to data/dynamics/fall/SEALED.json and is NOT printed.
fallfit.py plant  : planted D (physical orbits of fallmock.py on the places, sizes and masses of the real pairs).
fallfit.py open   : the one opening."""
import sys, glob, json, numpy as np; sys.path[:0] = ["programs/dynamics", "."]
import fall_sim as F, fallkappa as KP
from scipy.spatial import cKDTree; from scipy.optimize import minimize
D = "data/dynamics/fall/"; AU = F.AU; R0 = 8178.; GC = np.radians([266.4051, -28.936175]); GP = np.radians([192.85948, 27.12825]); vec = lambda a, d: np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]); XG, ZG = vec(*GC), vec(*GP); XG = XG - ZG * (XG @ ZG); XG /= np.linalg.norm(XG); YG = np.cross(ZG, XG)
EDGE = np.array([5e3, 1e4, 2e4, 5e4]); FOLD = (8., 2., 4.); SMIN = 1e4      # projected bins; 5,000 to 10,000 au only if the slow part is settled


def load(kind):
    Z = [np.load(f) for f in sorted(glob.glob(D + ("equal" if kind == 2 else "pairs") + "/*.npz")) if "tmp" not in f]; c = {k: np.concatenate([z[k][z["kind"] == kind] for z in Z]) for k in Z[0].files if k not in ("nwd", "nl", "kind")}; return c
def chance(c, kind, k=60):
    """share of chance pairs around every pair, from the moved copies: nearest neighbours in separation, distance, velocity error, velocity difference and density. The direction is not used"""
    q = np.c_[np.log(c["s"]) / .3, np.log(c["plx"]) / .3, np.log(c["sv"] + .03) / .4, np.minimum(c["dv"] / c["vm"], 4) / .6, c["dens"] / .25]; m = c["shift"] > 0; T, U = cKDTree(q[m]), cKDTree(q[~m]); f = FOLD[kind]
    d = np.maximum(T.query(q, k)[0][:, -1], 1e-6); n = U.query_ball_point(q, d, return_length=True, workers=1); return np.minimum(k / f / np.maximum(n, 1), 1.)      # moved pairs per real pair inside the same ball
def frame(c):
    """directions on the sky (east, north) of the pull of the Galaxy, of the rotation and of the pole, at every pair; size of the pull against the Sun"""
    a, d = np.radians(c["ra"]), np.radians(c["dec"]); e, n, r = np.c_[-np.sin(a), np.cos(a), 0 * a], np.c_[-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], vec(a, d).T; dist = 1000 / c["plx"]; p = R0 * XG - dist[:, None] * r; p -= np.outer(p @ ZG, ZG); R = np.linalg.norm(p, axis=1); g = p / R[:, None]; t = np.cross(ZG, g); return [np.c_[(x * e).sum(1), (x * n).sum(1)] for x in (g, t, np.tile(ZG, (len(a), 1)))], R0 / R
def slope(s, w): x = np.log(s / s.min()); return 1 + w.sum() / (w * x).sum()      # power law n(s), Hill estimate
def response(c, sl, al=1.): return KP.kappa(sl, al, n=12000)[0] * F.GG * (c["s"] / AU) ** 2 / (F.G * c["M"]) * c["gsize"]
def estimate(u, dirs, K, w):
    """D along each direction: weighted least squares of u.dir = D K |dir|^2; w = share of true pairs"""
    o = []
    for g in dirs: x = (u * g).sum(1); h = (g * g).sum(1); den = (w * w * K * K * h).sum(); o.append(((w * K * x).sum() / den, np.sqrt((w * w * K * K * h).sum() / 2) / den))
    return np.array(o)
CLUS = 5      # rule 1: pairs with more than 5 comoving neighbours in excess within 2 pc (fallclus.py) are dropped
def prepare(kind, rmax=.1, clus=True):
    c = load(kind); c["Rc"] = chance(c, kind); r = c["shift"] == 0
    # slope of the true separations: real minus moved pairs per bin, inside 330 pc
    b = np.geomspace(SMIN, 5e4, 9); v = c["plx"] > 3; y = np.histogram(c["s"][r & v], b)[0]; z = np.histogram(c["s"][~r & v], b)[0]; f = FOLD[kind]; e = np.sqrt(np.maximum(y, 1) + z / f ** 2); x = np.log(np.sqrt(b[1:] * b[:-1])); sl = 1 - minimize(lambda q: (((y - z / f - np.exp(q[0] + q[1] * (x - 10))) / e) ** 2).sum(), [np.log(max((y - z / f).max(), 1)), -1.], method="Nelder-Mead").x[1]
    good = r & (c["Rc"] < .5); ids, n = np.unique(np.r_[c["id1"][good], c["id2"][good]], return_counts=True); multi = set(ids[n > 1]); k = (c["Rc"] < rmax) & (c["s"] >= SMIN); k &= ~np.array([(a in multi) or (b in multi) for a, b in zip(c["id1"], c["id2"])]) | ~r
    if clus and kind < 2: z = np.load(D + "clus.npz"); bad = z["id2"][z["near"] - z["ring"] > CLUS]; miss = ~np.isin(c["id2"][k & r], z["id2"]); q = np.isin(c["id2"], bad) & r; print(f"clusters: {(q & k).sum()} pairs dropped, {miss.sum()} without a neighbour count"); k &= ~q
    c = {a: v[k] for a, v in c.items()}; c["dirs"], c["gsize"] = frame(c); c["u"] = np.c_[c["sealed_x"], c["sealed_y"]]; c["slope"] = float(sl); c["K"] = response(c, sl); return c
def fit(c, m, kind, u=None):
    """estimate on the real pairs in mask m, minus the dipole of the moved ones"""
    r = c["shift"] == 0; a = m & r; b = m & ~r; K = c["K"]; f = FOLD[kind]; u = c["u"] if u is None else u; dr = [g[a] for g in c["dirs"]]; E = estimate(u[a], dr, K[a], 1 - c["Rc"][a]); E0 = []
    for i, g in enumerate(c["dirs"]): den = ((1 - c["Rc"][a]) ** 2 * K[a] ** 2 * (g[a] ** 2).sum(1)).sum(); y = (1 - c["Rc"][b]) * K[b] * (c["u"][b] * g[b]).sum(1) / f; E0.append((y.sum() / den, np.sqrt((y ** 2).sum()) / den))
    E0 = np.array(E0); return np.c_[E[:, 0] - E0[:, 0], np.hypot(E[:, 1], E0[:, 1]), E0[:, 0]], int(a.sum())
def turned(n, g): p = g.uniform(0, 2 * np.pi, n); return np.c_[np.cos(p), np.sin(p)]
def plant(c, m, Dp, g, L):
    """directions of physical pairs with a planted D at the places of the real ones: orbit from the library (force f = D g a^2/(G M) along the pull of the Galaxy), seen from the Sun, with the separation of the real pair. Orbits with f > 0.1 are pulled apart and not used"""
    X, FG = L["X"], L["f"]; i = np.where(m)[0]; n = len(i); G3 = np.c_[c["dirs"][0][i], np.zeros(n)]; h = np.hypot(G3[:, 0], G3[:, 1]); z = np.sqrt(np.maximum(1 - h * h, 0)) * c["gz"][i]; G3[:, 2] = z      # pull in the frame east, north, away from us
    u = np.full((n, 2), np.nan); todo = np.arange(n); fac = F.GG * c["gsize"][i] / (F.G * c["M"][i])
    for _ in range(400):
        if not len(todo): break
        k = g.integers(X.shape[1], size=len(todo)); G_ = G3[todo]; b1 = np.cross(G_, np.array([.3, .5, .81])); b1 /= np.linalg.norm(b1, axis=1)[:, None]; b2 = np.cross(G_, b1); ph = g.uniform(0, 2 * np.pi, len(todo)); v1 = np.cos(ph)[:, None] * b1 + np.sin(ph)[:, None] * b2; v2 = np.cross(G_, v1); see = lambda x: x[:, :1] * G_ + x[:, 1:2] * v1 + x[:, 2:] * v2
        x = see(X[0][k]); s_ = np.hypot(x[:, 0], x[:, 1]); f = abs(Dp) * fac[todo] * (c["s"][i][todo] / AU / s_) ** 2
        for _ in range(3):
            fc = np.clip(f, 0, FG[-1]); j = np.clip(np.searchsorted(FG, fc) - 1, 0, len(FG) - 2); t = (fc - FG[j]) / (FG[j + 1] - FG[j]); y = X[j, k] * (1 - t)[:, None] + X[j + 1, k] * t[:, None]; x = see(y * np.r_[1. if Dp >= 0 else -1., 1, 1]); s_ = np.hypot(x[:, 0], x[:, 1]); f = abs(Dp) * fac[todo] * (c["s"][i][todo] / AU / s_) ** 2
        ok = (g.random(len(todo)) < (s_ / 1.995) ** (c["slope"] - 1)) & (f <= FG[-1]); u[todo[ok]] = x[ok, :2] / s_[ok, None]; todo = todo[~ok]
    bad = ~np.isfinite(u[:, 0]); u[bad] = turned(bad.sum(), g); return u, bad.mean()
def masks(c, kind):
    l = np.degrees(np.arctan2((vec(np.radians(c["ra"]), np.radians(c["dec"])).T @ YG), (vec(np.radians(c["ra"]), np.radians(c["dec"])).T @ XG))) % 360; b = np.degrees(np.arcsin(vec(np.radians(c["ra"]), np.radians(c["dec"])).T @ ZG)); a = np.ones(len(l), bool); M = {"all": a}
    for lo, hi in ((1e4, 2e4), (2e4, 5e4)): M[f"{lo:.0f} to {hi:.0f} au"] = (c["s"] >= lo) & (c["s"] < hi)
    for q in range(4): M[f"longitude {q * 90 - 45} to {q * 90 + 45}"] = ((l + 45) % 360 // 90) == q
    M["north"] = b > 0; M["south"] = b < 0; M["inside 300 pc"] = c["plx"] > 1000 / 300; M["beyond 300 pc"] = ~M["inside 300 pc"]; M["star 1 brighter"] = c["G1"] < c["G2"]; M["star 1 fainter"] = ~M["star 1 brighter"]; M["chance share < 3%"] = c["Rc"] < .03; return M
NM = ("white dwarf minus living star", "heavy minus light living star", "equal living stars, random labels")
if __name__ == "__main__":
    what = sys.argv[1]; S = {}
    for kind in ((0, 1, 2) if what == "nulls" else (0, 1)):
        c = prepare(kind); r = c["shift"] == 0; a, d = np.radians(c["ra"]), np.radians(c["dec"]); w = vec(a, d).T; dist = 1000 / c["plx"]; p = R0 * XG - dist[:, None] * w; p -= np.outer(p @ ZG, ZG); c["gz"] = np.sign((p * w).sum(1)); M = masks(c, kind); print(f"\n{NM[kind]}: {r.sum()} pairs, slope of separations {c['slope']:.2f}, mean chance share {c['Rc'][r].mean():.3f}, median mass {np.median(c['M'][r]):.2f}, median distance {np.median(dist[r]):.0f} pc", flush=True)
        if what == "nulls":
            g = np.random.default_rng(8)
            for nm, m in M.items():
                if (m & r).sum() < 30: continue
                E, n = fit(c, m, kind)
                if kind == 2: print(f"  {nm:22s} {n:6d} pairs: centre {E[0, 0]:+.5f} ({E[0, 0] / E[0, 1]:+.1f} s), rotation {E[1, 0] / E[1, 1]:+.1f} s, pole {E[2, 0] / E[2, 1]:+.1f} s", flush=True); continue
                S[f"{kind} {nm}"] = E[0].tolist(); T = [fit(c, m, kind, turned(len(r), g))[0][0, 0] for _ in range(60 if nm != "all" else 2000)]; print(f"  {nm:22s} {n:6d} pairs: error of D {E[0, 1]:.5f} (turned pairs {np.std(T):.5f}); NULLS rotation {E[1, 0]:+.5f} ({E[1, 0] / E[1, 1]:+.1f} s), pole {E[2, 0]:+.5f} ({E[2, 0] / E[2, 1]:+.1f} s); dipole of chance pairs taken off, in sigma: rotation {E[1, 2] / E[1, 1]:+.2f}, pole {E[2, 2] / E[2, 1]:+.2f}", flush=True)
        if what == "plant":
            g = np.random.default_rng(9); n = int(r.sum())
            for al in (1.0, 1.2):
                L = np.load(D + f"lib_{al}.npz")
                for hi in (5e4, 2e4):
                    m = r & (c["s"] < hi)
                    for Dp in (0., .001, .003):
                        T = []; B = []
                        for _ in range(100): v, bad = plant(c, m, Dp, g, L); u = np.zeros((len(r), 2)); u[m] = v; T.append(fit(c, m, kind, u)[0][:, 0] + fit(c, m, kind)[0][:, 2]); B.append(bad)
                        T = np.array(T); print(f"  e^{al}, 10,000 to {hi:.0f} au, planted {Dp:.4f}: one universe {T[0, 0]:+.5f}, mean of 100 {T[:, 0].mean():+.5f} +- {T[:, 0].std() / 10:.5f} (scatter {T[:, 0].std():.5f}); rotation {T[:, 1].mean():+.5f}, pole {T[:, 2].mean():+.5f}; no bound orbit for {np.mean(B):.3f}", flush=True)
        if what == "open":
            for nm, m in M.items():
                if (m & r).sum() < 30: continue
                E, n = fit(c, m, kind); print(f"  {nm:22s} {n:6d} pairs: D {E[0, 0]:+.5f} +- {E[0, 1]:.5f} ({E[0, 0] / E[0, 1]:+.1f} s)   rotation {E[1, 0]:+.5f}, pole {E[2, 0]:+.5f}")
    if what == "nulls": json.dump(S, open(D + "SEALED.json", "w"))
