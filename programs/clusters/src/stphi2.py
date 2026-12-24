"""Round 10, after the audit: slope of the speeds with phi2, spread along the normal of the orbital plane, model streams measured like the data.
stphi2.py data | models k n"""
import sys, os, glob, numpy as np, pandas as pd; N0 = "nodes/star-stream-c19-warm-only-in-orbit-plane"; N0 = N0 if os.path.isdir(N0) else "nodes/star-stream-c19-calm-across-its-path"; sys.path.insert(0, N0); import c19 as T
from scipy.optimize import minimize
def load():
    C = N0 + "/cache/"; desi, yuan, dr4 = (pd.read_parquet(C + f + ".parquet") for f in ("desi", "yuan", "dr4")); R = T.rot_fit(desi.TARGET_RA.values, desi.TARGET_DEC.values, desi.phi1.values, desi.phi2.values)
    a = pd.DataFrame(dict(id=desi.GAIA_SOURCE_ID.astype("int64"), V=desi.VRAD, eV=desi.VRAD_ERR, feh=desi.FEH, efeh=desi.FEH_ERR, prob=desi.stream_prob)).sort_values("eV").drop_duplicates("id"); a["eV"] = np.hypot(a.eV, .92); al = a.merge(dr4, left_on="id", right_on="source_id"); a = al[al.prob > .5]
    y = yuan[yuan.rv.notna() & (yuan.rv_err < 3)]; b = pd.DataFrame(dict(id=y.source_id, V=y.rv, eV=np.hypot(y.rv_err, .5), feh=y.feh, efeh=y.feh_err.fillna(.2), prob=1.)).drop_duplicates("id").merge(dr4, left_on="id", right_on="source_id")
    for k in ("pmra_error", "pmdec_error"): b[k] = np.hypot(b[k], .010 / 1.07)
    f1, f2 = T.frame(b.ra, b.dec, R); b = b[(f1 > -10) & (f1 < 40)]; new = b[~b.id.isin(al.id)]; both = pd.concat([a[~a.id.isin(b.id)], b]); return R, *(T.data(t, "C-19", R) for t in (a, new, both))
def design(D, slope):
    x = D["x"]; P = np.stack([x * 0 + 1, x, x * x], 1)
    if not slope: return P
    r = D["phi2"] - P @ np.linalg.lstsq(P, D["phi2"], rcond=None)[0]; return np.c_[P, r]                       # degrees from the middle line of the stars themselves
GR = np.linspace(.05, 30, 120)
def spread(y, e, P):
    """spread with the track integrated out: median, 2.5, 97.5 percent; track and errors at the median"""
    W = 1 / (GR[:, None]**2 + e**2); A = np.einsum("gi,ij,ik->gjk", W, P, P); b = np.einsum("gi,ij,i->gj", W, P, y); t = np.linalg.solve(A, b[..., None])[..., 0]; q = (W * (y - t @ P.T)**2).sum(1); l = .5 * np.log(W).sum(1) - .5 * np.linalg.slogdet(A)[1] - .5 * q; p = np.exp(l - l.max()); c = np.cumsum(p) / p.sum(); s = np.interp([.5, .025, .975], c, GR); i = np.argmin(np.abs(GR - s[0])); return s, t[i], np.sqrt(np.diag(np.linalg.inv(A[i])))
def tie(r1, r2, D): w = 1 / np.sqrt((36 + D["eV"]**2) * (49 + D["ea"]**2)); return (r1 * r2 * w).sum() / np.sqrt((r1 * r1 * w).sum() * (r2 * r2 * w).sum())
def measure(D):
    o = {}
    for k in (0, 1):
        P = design(D, k); s1, t1, e1 = spread(D["V"], D["eV"], P); s2, t2, e2 = spread(D["al"], D["ea"], P); s3, t3, e3 = spread(D["ac"], D["eb"], P); o["s%d" % k] = (s1, s2, s3); o["tie%d" % k] = tie(D["V"] - P @ t1, D["al"] - P @ t2, D)
        if k: o["b"] = (t1[3], t2[3], t3[3]); o["eb"] = (e1[3], e2[3], e3[3]); o["w2"] = P[:, 3].std()
    return o
class Full:
    """core with a full 3 x 3 spread, wing, field; tracks quadratic in phi1, with or without a slope in phi2"""
    def __init__(s, D, slope, bg, fb=0.):
        s.fb = fb; s.D, s.bg, s.P = D, bg, design(D, slope); s.k = s.P.shape[1]; s.Y = np.stack([D["V"], D["al"], D["ac"]], 1); n = len(D["x"]); E = np.zeros((n, 3, 3)); E[:, 0, 0], E[:, 1, 1], E[:, 2, 2] = D["eV"]**2, D["ea"]**2, D["eb"]**2; E[:, 1, 2] = E[:, 2, 1] = D["cab"]; s.E = E; s.fe = T.g(D["fe"] + 3.36, .2**2 + D["efe"]**2)
    def lnL(s, t):
        if np.abs(t[:3]).max() > 4.5: return -1e12
        S = T.cov(t[:6]); r = s.Y - s.P @ t[9:].reshape(3, s.k).T; f = 1 / (1 + np.exp(-t[6])); w = .5 / (1 + np.exp(-t[7])); L = 1.8 + np.exp(t[8]); d = 0
        for u, h, e in ((1 - w, 1., 0.), (w, L * L, 0.)) if not s.fb else (((1 - w) * (1 - s.fb), 1., 0.), (w * (1 - s.fb), L * L, 0.), ((1 - w) * s.fb, 1., 144.), (w * s.fb, L * L, 144.)): C = h * S + s.E; C[:, 0, 0] += e; q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); d = d + u * np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3)
        return np.log(f * d * s.fe + (1 - f) * s.bg + 1e-300).sum() - .5 * ((t[3:6] / 15)**2).sum() - np.sqrt(np.diag(S)).sum() / 40 + t[:3].sum() - .5 * (((t[6] - 2.5) / 2)**2 + ((t[7] + .5) / 1.2)**2 + ((t[8] - .7) / .5)**2)
    def sample(s, M=60000, seed=0):
        t = np.r_[1.8, 1.8, .8, 0, 0, 0, 2.5, -.5, .7, np.linalg.lstsq(s.P, s.Y, rcond=None)[0].T.ravel()]; t = minimize(lambda q: -s.lnL(q), t, method="Powell", options=dict(maxiter=15)).x; n = len(t); rng = np.random.default_rng(seed); c = np.diag(np.r_[.2, .2, .3, 2, 1, 1, .5, .5, .3, np.full(n - 9, 1.5)] * .25); l = s.lnL(t); o = []; sc = 1.; a = 0
        for i in range(M):
            y = t + sc * c @ rng.normal(size=n); m = s.lnL(y)
            if np.log(rng.random()) < m - l: t, l = y, m; a += 1
            o.append(t)
            if i % 400 == 399:
                sc *= np.exp(a / 400 - .25); a = 0
                if i in range(1199, M // 2, 400): c = np.linalg.cholesky(np.cov(np.array(o[i // 2:]).T) * 2.4**2 / n + 1e-9 * np.eye(n)); sc = min(max(sc, .3), 1.5)
        s.X = np.array(o[M // 2:])[::10]; return s.X
def normal(R, D, q=1.):
    """components (sight, along, across) of the normal of the orbital plane at each star: place and speed of the stream there"""
    m = T.ME["C-19"]; f1, f2 = np.radians(D["phi1"]), np.radians(D["phi2"]); r = np.array([np.cos(f2) * np.cos(f1), np.cos(f2) * np.sin(f1), np.sin(f2)]); p = np.array([-np.sin(f1), np.cos(f1), 0 * f1]); w = np.array([-np.sin(f2) * np.cos(f1), -np.sin(f2) * np.sin(f1), np.cos(f2)]); x0 = (T.AG @ R.T).T @ T.SX; t = design(D, 0) @ np.linalg.lstsq(design(D, 0), np.stack([D["V"], D["al"], D["ac"]], 1), rcond=None)[0]; sx = T.sun(D["phi1"], D["phi2"], R); al, ac = (t[:, 1] - sx[0]) * q + sx[0], (t[:, 2] - sx[1]) * q + sx[1]; X = r * 18 * q + x0[:, None]; v = r * t[:, 0] + p * al + w * ac; n = np.cross(X.T, v.T); n /= np.linalg.norm(n, axis=1)[:, None]; return np.stack([(n * r.T).sum(1), (n * p.T).sum(1), (n * w.T).sum(1)], 1)
Q = lambda s: "%.1f (%.1f to %.1f)" % tuple(np.percentile(s, [50, 2.5, 97.5]))
if __name__ == "__main__" and sys.argv[1] == "data":
    R, *DD = load(); rng = np.random.default_rng(5)
    for l, D in zip(("DESI", "new", "all"), DD):
        o = measure(D); print("==", l, len(D["x"]), "| slopes per degree: sight %.1f +- %.1f, along %.1f +- %.1f, across %.1f +- %.1f" % tuple(np.c_[o["b"], o["eb"]].ravel()), "| scatter of phi2 %.2f" % o["w2"], "| tie %.2f -> %.2f" % (o["tie0"], o["tie1"]), "| spreads", [("%.1f" % a[0], "%.1f" % b[0]) for a, b in zip(o["s0"], o["s1"])], flush=True)
        P = design(D, 1); s = [x[0] for x in o["s1"]]; W = [1 / (s[0]**2 + D["eV"]**2), 1 / (s[1]**2 + D["ea"]**2)]
        def b2(z): p = np.c_[P[:, :3], z]; return [np.linalg.solve((p.T * w) @ p, (p.T * w) @ y)[3] for w, y in zip(W, (D["V"], D["al"]))]
        t0 = b2(P[:, 3]); H = np.array([b2(P[rng.permutation(len(P)), 3]) for _ in range(20000)]); d0 = t0[0] - t0[1]; dh = H[:, 0] - H[:, 1]; print("   slope difference %.1f: shuffled phi2 as large, both signs %.5f, this sign %.5f | sight alone %.4f, along alone %.4f" % (d0, (np.abs(dh) >= abs(d0)).mean(), (dh >= d0).mean(), (np.abs(H[:, 0]) >= abs(t0[0])).mean(), (np.abs(H[:, 1]) >= abs(t0[1])).mean()), flush=True)
        for k in (0, 1):                                                                            # tie, track fitted again in every shuffle
            p = design(D, k); w = [1 / (49 + D["eV"]**2), 1 / (49 + D["ea"]**2)]; H1, H2 = (np.eye(len(p)) - p @ np.linalg.solve((p.T * u) @ p, p.T * u) for u in w); r1, r2 = H1 @ D["V"], H2 @ D["al"]; c0 = tie(r1, r2, D); c = []
            for _ in range(20000): j = rng.permutation(len(p)); c.append(tie(r1, H2 @ r2[j], D))
            print("   tie %s: %.2f, by chance (track fitted again) %.4f" % (("without slope", "slope in phi2 taken out")[k], c0, np.mean(np.array(c) <= c0)), flush=True)
        m = T.ME["C-19"]; bg = T.field(D, np.array([m["vg"], 0, 0]))
        for k in (0, 1):
            F = Full(D, k, bg); X = F.sample(); S = np.array([T.cov(x) for x in X]); nn = {q: normal(R, D, q) for q in (.9, 1., 1.1)}; cn = {q: np.sqrt(np.einsum("ij,gjk,ik->gi", n, S, n).mean(1)) for q, n in nn.items()}
            print("   full fit (wing, field)%s: sight %s | along %s | across %s | along the normal %s, at 16.2 kpc %s, at 19.8 %s" % ((", slope in phi2" if k else ""), *(Q(np.sqrt(S[:, i, i])) for i in range(3)), Q(cn[1.]), Q(cn[.9]), Q(cn[1.1])), "| tie", Q(S[:, 0, 1] / np.sqrt(S[:, 0, 0] * S[:, 1, 1])), "| slopes " + ", ".join("%.1f +- %.1f" % (X[:, 9 + 4 * i + 3].mean(), X[:, 9 + 4 * i + 3].std()) for i in range(3)) if k else "", flush=True)
        if l == "all": n = nn[1.]; print("   normal: parts in sight, along, across", n.mean(0).round(2), "| angle normal to across", np.degrees(np.arccos(np.abs(n[:, 2]))).mean().round(1), "| line of sight out of the plane", np.degrees(np.arcsin(np.abs(n[:, 0]))).mean().round(1))
        if l == "all":
            i = np.argsort(np.hypot(D["ea"], D["eb"])); D9 = {a: b[np.sort(i[10:])] for a, b in D.items()}; print("   without the ten sharpest: across", spread(D9["ac"], D9["eb"], design(D9, 0))[0].round(1))
def model(f, R):
    """stars of a model stream as they would be seen at a fixed distance: phi1, phi2, sight, along, across; window and cleaning as in stpred.py"""
    f1, f2, d, m1, m2, v = np.load(f)["o"].astype(float); i = (f1 > -10) & (f1 < 38) & (np.abs(f2) < 12) & (d < 40)
    if i.sum() < 60: return None
    x = (f1 - 14) / 15; k = i.copy(); q = lambda y, k, o=2: np.polyval(np.polyfit(x[k], y[k], o), x)
    for _ in range(8): r = f2 - q(f2, k); k = i & (np.abs(r) < 5)
    dm = np.median(d[k]); sx = T.sun(f1, f2, R); al, ac = T.K * dm * m1 + sx[0], T.K * dm * m2 + sx[1]; g = k & (np.abs(v - np.median(v[k])) < 80)
    for _ in range(6): Y = [y - q(y, g) for y in (v, al, ac)]; g = k & (np.abs(Y[0]) < 45) & (np.abs(Y[1]) < 90) & (np.abs(Y[2]) < 45)
    if g.sum() < 40: return None
    return f1[g], f2[g], v[g], al[g], ac[g]
if __name__ == "__main__" and sys.argv[1] == "models":
    k0, n0 = int(sys.argv[2]), int(sys.argv[3]); R, _, _, D = load(); O = []; L = sorted(glob.glob("data/clusters/r11/sim/C-19_*.npz")); cab = D["cab"]
    for z, f in enumerate(L):
        if z % n0 != k0: continue
        M = model(f, R); c, s = os.path.basename(f)[5:-4].rsplit("_", 1)
        if M is None: continue
        f1, f2, v, al, ac = M; x = (f1 - 10) / 25; big = dict(x=x, phi2=f2); P = design(big, 1); rb = lambda y, p: p @ np.linalg.lstsq(p, y, rcond=None)[0]; tr = [np.linalg.lstsq(P, y, rcond=None)[0][3] for y in (v, al, ac)]; s0, s1 = np.std(v - rb(v, P[:, :3])), np.std(v - rb(v, P)); rng = np.random.default_rng(z); near = [np.argsort(np.abs(f1 - p))[:max(12, len(f1) // 40)] for p in D["phi1"]]
        for m in range(40):
            j = np.array([rng.choice(n) for n in near]); ch = rng.normal(size=(2, len(j))); ea, eb = D["ea"], D["eb"]; r = cab / ea / eb; E = dict(x=x[j], phi1=f1[j], phi2=f2[j], V=v[j] + rng.normal(size=len(j)) * D["eV"], al=al[j] + ea * ch[0], ac=ac[j] + eb * (r * ch[0] + np.sqrt(1 - r * r) * ch[1]), eV=D["eV"], ea=ea, eb=eb); o = measure(E)
            O.append((c, int(s), m, *(a[0] for a in o["s0"]), *(a[0] for a in o["s1"]), o["tie0"], o["tie1"], *o["b"], *o["eb"], o["w2"], *tr, s0, s1, P[:, 3].std()))
        print(c, s, flush=True)
    pd.DataFrame(O, columns="case seed mock sight along across sight1 along1 across1 tie tie1 bs ba bc es ea ec w2 ts ta tc t0 t1 tw".split()).to_parquet("data/clusters/r11/phi2_%d.parquet" % k0)

if __name__ == "__main__" and sys.argv[1] == "more":
    R, D1, D2, D = load(); m = T.ME["C-19"]
    for l, D_ in (("all", D), ("DESI", D1)):
        bg = T.field(D_, np.array([m["vg"], 0, 0]))
        for k in (0, 1): F = Full(D_, k, bg, .2); X = F.sample(80000); S = np.array([T.cov(x) for x in X]); print(l, "20 percent double stars", ("", "slope in phi2")[k], "sight", Q(np.sqrt(S[:, 0, 0])), "across", Q(np.sqrt(S[:, 2, 2])), flush=True)
        o = [measure({a: np.delete(b, i) for a, b in D_.items()}) for i in range(len(D_["x"]))]; b = np.array([z["b"] for z in o]); print(l, "leave one out: slope sight %.1f to %.1f, along %.1f to %.1f; tie without slope up to %.2f" % (b[:, 0].min(), b[:, 0].max(), b[:, 1].min(), b[:, 1].max(), max(z["tie1"] for z in o)))
    for q in (.9, 1.1): E = dict(D); sx = T.sun(D["phi1"], D["phi2"], R); E["al"], E["ea"], E["ac"], E["eb"] = (D["al"] - sx[0]) * q + sx[0], D["ea"] * q, (D["ac"] - sx[1]) * q + sx[1], D["eb"] * q; o = measure(E); print("distance x", q, "slopes", np.round(o["b"], 1), "tie", round(o["tie0"], 2), round(o["tie1"], 2))
    # one fold more: other shapes, for the count of looks
    P = design(D, 1); r = P[:, 3]
    for l, z in (("phi2 squared", r * r), ("phi1 x phi2", r * D["x"])):
        for n, y, e, s0 in (("sight", D["V"], D["eV"], 6.7), ("along", D["al"], D["ea"], 5.6), ("across", D["ac"], D["eb"], 1.6)): A = np.c_[P, z]; w = 1 / (s0**2 + e**2); C = np.linalg.inv((A.T * w) @ A); print(l, n, "%.1f +- %.1f" % ((C @ (A.T * w) @ y)[4], C[4, 4]**.5), end=" | ")
        print()
