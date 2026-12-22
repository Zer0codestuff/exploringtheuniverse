"""Joint nested sampling of Gaia positions, Gaia G and nightly ASAS-SN / ZTF light curves for one event of ground_auto.py. joint_ground.py source_id mode [nlive] [skip series,...]
mode dark: one dark lens, no other light. blend: light 1-fs at the place of the lens in the Gaia window (fs 0.3 to 1), centroid computed with it (luminous lens). far: the same light does not take part in the position shift but dilutes it (unrelated neighbour at a fixed place, first order).
extra.csv (skym_series.py) is used when present.
ASAS-SN: share of the star in the aperture free per band (0.5 to 1.05). Errors of every series are scaled to the best fit (reduced chi2 = 1), points beyond 4 sigma of the best fit are dropped. Flat priors: t0 +- 0.2 yr, ln tE +- 0.8, u0 -4..4, piE vector -1.5..1.5; theta_E flat, marginalised."""
import sys, os, numpy as np, pandas as pd, importlib.util
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.dont_write_bytecode = True
f = importlib.util.spec_from_file_location("V", "nodes/position-led-microlensing-dr4/verify.py"); V = importlib.util.module_from_spec(f); f.loader.exec_module(V)
from scipy.optimize import least_squares
SYS = {"ZTF g": float(os.environ["SYSG"]), "ZTF r": float(os.environ["SYSR"])} if "SYSG" in os.environ else {}
TIGHT = "TIGHT" in os.environ                                                           # errors of every series scaled to reduced chi2 = 1 downwards too (Gaia errors are otherwise only scaled up)
SC = os.environ.get("PRIOR") == "scalar"                                            # flat prior on the length of the parallax vector instead of on its components
def setup(s, skip=()):
    o = f"data/lensing/auto/{s}"; a = pd.read_csv(o + "/astrometry.csv"); g = pd.read_csv(o + "/gaia_g.csv"); z = pd.read_csv(o + "/ground.csv.gz"); st = pd.read_csv(o + "/stars.csv").iloc[0]; P = []; P.append(dict(lab="Gaia G", t=g.t.values, E=g.pE.values, N=g.pN.values, y=1e3 * (g.mag.median() - g.mag.values), e=1e3 * g.err.values, cam=np.ones((len(g), 1)), free=False))
    for lab, x in z.groupby("series"):
        if lab in skip: continue
        cam = pd.get_dummies(x.camera).values.astype(float); cam = cam[:, cam.sum(0) > 8]; y = x.star.values.astype(float); k = np.isfinite(y) & (cam.sum(1) > 0); t = x.t.values[k]; E, N = V.sun(t, st.ra, st.dec); P.append(dict(lab=lab, t=t, E=E, N=N, y=-y[k], e=np.full(k.sum(), 1.4826 * np.median(np.abs(np.diff(y[k]))) / 1.414) / np.sqrt(np.minimum(x.n.values[k], 4)), cam=cam[k], free=lab.startswith("ASAS")))
        if SYS and lab in SYS: P[-1].update(sys=SYS[lab], s18=t < 1.4)
    if os.path.exists(o + "/extra.csv") and "extra" not in skip:
        x = pd.read_csv(o + "/extra.csv").dropna(); x = x.groupby("series").filter(lambda q: len(q) > 5); E, N = V.sun(x.t.values, st.ra, st.dec); P.append(dict(lab="SkyMapper+NEOWISE", t=x.t.values, E=E, N=N, y=-x.star.values, e=x.err.values, cam=pd.get_dummies(x.camera).values.astype(float), free=False))
    t = a.t.values; S, C = np.sin(a.scan_angle.values), np.cos(a.scan_angle.values); A = dict(t=t, S=S, C=C, E=a.pE.values, N=a.pN.values, X=np.column_stack([S, C, a.parallax_factor, t * S, t * C]), w=a.w.values, e=a.sigma.values); return A, P
def amp(q, t, E, N): x, y = V.u(q, t, E, N); z = x * x + y * y; return (z + 2) / np.sqrt(z * (z + 4)), x, y, z
def phot(q, fs, P, sh):
    out = []; i = 0
    for p in P:
        m = amp(q, p["t"], p["E"], p["N"])[0]; h = fs
        if p["free"]: h = fs * sh[i]; i += 1
        y = p["y"] - 2500 * np.log10(h * (m - 1) + 1); W = p["cam"] / p["e"][:, None] ** 2; b = (W * y[:, None] * p["k"][:, None]).sum(0) / ((W * p["k"][:, None]).sum(0) + 1e-12); v = y - p["cam"] @ b
        if p.get("sys"):                                                                       # season-wide zero-point error of ZTF in 2018, Gaussian prior, solved together with the camera levels
            c = p["cam"] - 0.; a = p["s18"] * 1.; iv = p["k"] / p["e"] ** 2; aw = a - c @ ((c * (iv * a)[:, None]).sum(0) / ((c * iv[:, None]).sum(0) + 1e-12)); o = (aw * iv * v).sum() / ((aw * iv * a).sum() + 1 / p["sys"] ** 2); v = v - aw * o; v = np.r_[v / p["e"]]; j = np.argmax(p["k"]); v[j] = np.sign(v[j] or 1) * np.hypot(v[j], o / p["sys"]); out.append(v); continue
        out.append(v / p["e"])
    return out
def astro(q, fs, A, far):
    m, x, y, z = amp(q, A["t"], A["E"], A["N"]); c = fs * m / (fs * m + 1 - fs); k = c * (z + 3) / (z + 2) - 1 if not far else c / (z + 2); D = (A["S"] * x + A["C"] * y) * k; X = np.column_stack([A["X"], D]) / A["e"][:, None]; b = np.linalg.lstsq(X, A["w"] / A["e"], rcond=None)[0]; return A["w"] / A["e"] - X @ b, b, X
def main(s, mode, nlive=400, skip=()):
    A, P = setup(s, skip); nf = sum(p["free"] for p in P); far = mode == "far"; blend = mode != "dark"
    for p in P: p["k"] = np.ones(len(p["t"]), bool)
    import re; T = open(f"data/lensing/auto/{s}/result.txt").read(); t0, tE, u0 = [float(x) for x in re.search(r"t0 ([\d.]+), tE (\d+) d, \|u0\| ([\d.]+)", T).groups()]; pi = float(re.search(r"piE ([\d.]+)", T).group(1)); un = lambda x: (x[:5], x[5] if blend else 1., x[5 + blend:])
    def fun(x): q, fs, sh = un(x); r, b, _ = astro(q, fs, A, far); return np.concatenate([r + (0 if b[-1] > 0 else 5)] + [np.clip(v * p["k"], -20, 20) for v, p in zip(phot(q, fs, P, sh), P)])
    best = None; lo = np.r_[t0 - 2017.7, np.log(tE / 365.25) - 1, -4, -1.5, -1.5, [.3] * blend, [.5] * nf]; hi = np.r_[t0 - 2017.3, np.log(tE / 365.25) + 1, 4, 1.5, 1.5, [1.] * blend, [1.05] * nf]
    for rnd in range(3):
        x0s = [np.r_[t0 - 2017.5, np.log(tE / 365.25), sg * u0, pi * np.sin(h), pi * np.cos(h), [.95] * blend, [.95] * nf] for sg in (1, -1) for h in np.arange(0, 6.2, .785)] if rnd == 0 else [best.x] + [np.r_[best.x[:2], -best.x[2], best.x[3] * a, best.x[4] * c, best.x[5:]] for a in (1, -1) for c in (1, -1)]
        rs = [least_squares(fun, np.clip(x, lo + 1e-6, hi - 1e-6), bounds=(lo, hi), x_scale=np.r_[.01, .05, .05, .05, .05, [.05] * (blend + nf)], max_nfev=80) for x in x0s]; best = min(rs, key=lambda r: r.cost); q, fs, sh = un(best.x)
        for v, p in zip(phot(q, fs, P, sh), P): c = max(1.4826 * np.median(np.abs(v[p["k"]])), .1); p["k"] = np.abs(v) < 4 * c; p["e"] = p["e"] * max(np.sqrt(np.mean(v[p["k"]] ** 2)), 1. if p["lab"] in ("Gaia G", "SkyMapper+NEOWISE") and not TIGHT else .1)
    r, b, _ = astro(q, fs, A, far); ra = max(1., (r @ r / (len(r) - 9)) ** .5) if not TIGHT else (r @ r / (len(r) - 6)) ** .5; A["e"] = A["e"] * ra; pr = phot(q, fs, P, sh); print(s, mode, "best: t0 %.4f tE %.1f u0 %.3f piE %.3f %.3f" % (2017.5 + q[0], np.exp(q[1]) * 365.25, q[2], q[3], q[4]), "fs %.3f" % fs, "shares", np.round(sh, 3), "thE %.3f" % b[-1], "M %.2f" % (b[-1] / 8.144 / np.hypot(q[3], q[4])), "astro chi2 %.1f/%d" % (r @ r, len(r)), "; ".join("%s n %d scatter %.1f" % (p["lab"], p["k"].sum(), np.median(p["e"])) for p in P)); [print("   event points", p["lab"], [(round(float(t), 3), round(float(y), 1), round(float(y - v * e), 1), round(float(e), 1)) for t, y, v, e in zip(p["t"], p["y"] - p["y"][np.abs(p["t"]) > 1.5].mean() * 0, w, p["e"]) if -.5 < t < 1.05]) for p, w in zip(P, pr) if p["lab"][:3] == "Sky"]
    import dynesty; lo = lo.copy(); hi = hi.copy(); lo[0], hi[0] = q[0] - .15, q[0] + .15; lo[1], hi[1] = q[1] - .6, q[1] + .6
    def ll(x):
        q, fs, sh = un(x); r, b, X = astro(q, fs, A, far); iv = np.linalg.inv(X.T @ X)[-1, -1]; c = r @ r + sum(((v * p["k"]) ** 2).sum() for v, p in zip(phot(q, fs, P, sh), P)); return -.5 * c + .5 * np.log(iv) - (0 if b[-1] > 0 else 50) - (np.log(np.hypot(q[3], q[4]) + 1e-4) if SC else 0.), np.array([b[-1], iv ** .5, b[2], r @ r, c])
    n = dynesty.NestedSampler(ll, lambda v: lo + v * (hi - lo), len(lo), nlive=nlive, sample="rwalk", walks=30, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.3, print_progress=False); Z = n.results; p = np.exp(Z.logwt - Z.logz[-1]); g = np.random.default_rng(2); i = g.choice(len(p), 20000, p=p / p.sum()); X = Z.samples[i]; B = Z.blob[i]; th = np.abs(B[:, 0] + B[:, 1] * g.normal(size=len(i))); pi = np.hypot(X[:, 3], X[:, 4])
    d = pd.DataFrame(X, columns=["t0", "lntE", "u0", "piE_E", "piE_N"] + ["fs"] * blend + ["sh%d" % j for j in range(nf)]); d["thE"] = th; d["piE"] = pi; d["M"] = th / 8.144 / pi; d["mu"] = th / np.exp(d.lntE); d["plx"] = B[:, 2]; d["pi_rel"] = th * pi; d["chi2"] = B[:, 4]; tag = mode + ("_sys" if SYS else "") + ("_sc" if SC else "") + ("_t" if TIGHT else "") + ("" if not skip else "_no" + "".join(x.split()[-1] for x in skip)); d.to_parquet(f"data/lensing/auto/{s}/joint_{tag}.parquet"); f = lambda x: "%.3f (%.3f to %.3f; 95%% %.3f to %.3f)" % tuple(np.quantile(x, [.5, .16, .84, .025, .975]))
    print("  lnZ %.1f, best chi2 %.1f" % (Z.logz[-1], Z.blob[:, 4].min())); [print("  %-7s %s" % (c, f(d[c]))) for c in ["thE", "piE", "piE_E", "piE_N", "u0", "M", "mu", "pi_rel", "plx"] + ["fs"] * blend + ["sh%d" % j for j in range(nf)]]; print("  P(M<1.1) %.4f P(M<1.4) %.4f P(M>2.2) %.4f P(M>3) %.4f P(M>5) %.4f; source mu, plx included; u0>0 share %.2f" % (*[(d.M < x).mean() for x in (1.1, 1.4)], *[(d.M > x).mean() for x in (2.2, 3, 5)], (d.u0 > 0).mean()), flush=True)
if __name__ == "__main__": main(int(sys.argv[1]), sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 400, sys.argv[4].split(",") if len(sys.argv) > 4 else ())
