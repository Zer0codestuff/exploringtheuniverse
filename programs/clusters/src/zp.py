"""Round 5 goal 2: parallax zero point from orbits. Protocol in LOG.md. zp.py sim [Z in mas] | blind | open
r = ln(a0 / (a1 plx)) = ln s - Z / plx - dimming + b rel^2 + noise. In mode blind a secret factor and offset are added when r is made, so no code after that sees the true values."""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics"]; import zpfore as Z0, zpfore2 as Z2, ocwd as O
from scipy.optimize import minimize; from scipy.special import erfcx, erfc
B = "data/clusters/r5/"; C = 29.7847
def m1dwarf(MG): return np.interp(MG, [3, 4, 4.8, 5.5, 6.3, 7.2, 8], [1.35, 1.12, 1.0, .9, .78, .68, .6])
MSm, MSg = np.array([.1, .2, .3, .4, .5, .6, .7, .8, .9, 1., 1.1, 1.2, 1.4, 1.7]), np.array([15., 12.2, 11., 10., 9.1, 8., 7.1, 6.2, 5.4, 4.75, 4.2, 3.8, 3.0, 2.1])
def comp(A, M1): g = np.linspace(.02, 4, 800); return np.array([np.interp(a, g / (m + g) ** (2 / 3), g) for a, m in zip(A, M1)])
def load(rmax=.08, wide=False):
    d = Z2.sel(Z0.base()); g = pd.read_parquet(B + "gs.parquet").drop_duplicates("source_id"); d = d.merge(g, on="source_id", how="inner"); d["yr"] = d.period / 365.25; d["m1"] = np.where(d.MG > 2.9, m1dwarf(d.MG), 1.4); si = np.sin(np.radians(d.inclination))
    d = d[(d.parallax > .3) & (d.rel < rmax) & ~d.yr.between(.8, 1.2) & (d.yr < 5) & (d.eccentricity < .8) & (si > .3)].copy(); d["m2"] = comp(d.A.values, d.m1.values); f = 10 ** (-.4 * (np.interp(d.m2, MSm, MSg) - d.MG)); f = f / (1 + f); d["dim"] = -np.log(np.clip(1 - f / (d.m2 / (d.m1 + d.m2)), .2, None))
    d["kind"] = np.where(d.MG.between(3, 8) & (d.A > (.38 if wide else .42) * d.m1 ** (1 / 3)), "D", np.where((d.MG < 2.6) & (d.nueff < 1.55), "G", "x")); d = d[(d.kind != "x")].copy(); d["dim"] = np.where(d.kind == "G", d.dim, 0.); d = d[d.dim < (.06 if wide else .04)]; d["zp"] = d.tentative_parallax_bias; return d.reset_index(drop=True)
def ratio(d, a0, K, e, inc): return np.log(a0 * C * np.sin(np.radians(inc)) / (K * d.yr * np.sqrt(1 - e ** 2) * d.parallax))
def real(d, blind=True):
    b = json.load(open(B + "blind.json")) if blind else dict(lnf=0., z0=0.); return (ratio(d, d.semi_major_axis, d.semi_amplitude_primary, d.eccentricity, d.inclination) + b["lnf"] + b["z0"] / d.parallax).values
def sim(d, seed, Zp=-.03, lns=.01, k=1., tail=.25, cdim=.7, post=False):
    """true orbits = the listed ones; noise put into the four Thiele-Innes elements, the two velocity components and the eccentricity vector, then everything is measured again"""
    g = np.random.default_rng(seed); n = len(d); a, i, w = d.semi_major_axis.values, np.radians(d.inclination.values), g.uniform(0, 2 * np.pi, n); D = np.where(d.kind == "D", 1., 0.); t = g.random(n) < tail * D; li = np.where(t, -g.exponential(.12, n), 0.) - np.where(g.random(n) < cdim, d.dim, 0.)
    A0, B0, F0, G0 = a * np.cos(w), a * np.sin(w) * np.cos(i), -a * np.sin(w), a * np.cos(w) * np.cos(i); s = d.semi_major_axis_error.values * k; A1, B1, F1, G1 = (x + s * g.normal(size=n) for x in (A0, B0, F0, G0)); u = (A1 ** 2 + B1 ** 2 + F1 ** 2 + G1 ** 2) / 2; v = A1 * G1 - B1 * F1; a_ = np.sqrt(u + np.sqrt(np.maximum(u * u - v * v, 0))); i_ = np.degrees(np.arccos(np.clip(v / a_ ** 2, -1, 1)))
    sK = d.semi_amplitude_primary_error.values * k; K_ = np.hypot(d.semi_amplitude_primary + sK * g.normal(size=n), sK * g.normal(size=n)); se = d.eccentricity_error.values * k; e_ = np.clip(np.hypot(d.eccentricity + se * g.normal(size=n), se * g.normal(size=n)), 0, .95)
    r0 = ratio(d, d.semi_major_axis, d.semi_amplitude_primary, d.eccentricity, d.inclination); r = (ratio(d, a_, K_, e_, i_) - r0 + lns + np.log1p(-Zp / d.parallax) + li).values
    if not post: return r
    x = d.copy(); x["rr"] = r; x["ra"] = d.semi_major_axis_error / a_; x["rK"] = d.semi_amplitude_primary_error / K_; x["ri"] = np.abs(1 / np.tan(np.radians(i_))) * np.radians(d.inclination_error); x["rel"] = np.sqrt(x.ra ** 2 + x.rK ** 2 + x.ri ** 2 + d["re"] ** 2)
    s1, s2 = np.hypot(x.ra, .01), np.sqrt(x.rK ** 2 + x.ri ** 2 + d["re"] ** 2 + .01 ** 2); la = np.log(a_ / d.semi_major_axis); l1 = np.log(K_ * np.sqrt(1 - e_ ** 2) / np.sin(np.radians(i_)) / (d.semi_amplitude_primary * np.sqrt(1 - d.eccentricity ** 2) / np.sin(np.radians(d.inclination)))); x["A"] = d.A * np.exp((la / s1 ** 2 + l1 / s2 ** 2) / (1 / s1 ** 2 + 1 / s2 ** 2))      # cuts are made on the noisy values
    return x[(x.rel < .08) & (e_ < .8) & (np.sin(np.radians(i_)) > .3) & ((x.kind == "G") & (x.dim < .04) | (x.A > .42 * x.m1 ** (1 / 3)))].reset_index(drop=True)
def nll(p, r, ip, s2, rel2, dim, D):
    ls, Zp, b, lk, lt, w, lam, c = p; m = ls + np.log1p(np.clip(-Zp * ip, -.9, None)) + b * rel2 - c * dim; v = np.exp(2 * lk) * s2 + np.exp(2 * lt); s = np.sqrt(v); x = r - m; g = np.exp(-.5 * x * x / v) / s / 2.5066283
    if D: z = (x / lam + v / lam ** 2) ; q = (s / lam + x / s) / 1.41421356; em = np.where(q > -5, .5 / lam * np.exp(-.5 * x * x / v) * erfcx(np.clip(q, -5, None)), .5 / lam * np.exp(np.minimum(z - .5 * v / lam ** 2, 50)) * erfc(q)); g = (1 - w) * g + w * em
    return -np.log(.98 * g + .02 * np.exp(-.5 * (x / .5) ** 2) / 1.2533).sum()
def fit(d, r, kind, b=None, start=None):
    D = kind == "D"; ip, s2, r2, dm = 1 / d.parallax.values, d.rel.values ** 2, d.rel.values ** 2, d.dim.values; free = [0, 1, 3, 4] + ([5, 6] if D else [7]) + ([2] if b is None else []); p0 = np.array([np.median(r), 0., 0. if b is None else b, 0., -4., .3, .12, .7])
    if start is not None: p0 = start.copy()
    lo = np.array([-.5, -.3, -8, -1, -7, .0, .02, -1.]); hi = np.array([.5, .3, 8, 1.5, -2, .95, 1., 3.]); f = lambda q: nll(np.r_[tuple(q[free.index(j)] if j in free else p0[j] for j in range(8))], r, ip, s2, r2, dm, D); z = minimize(f, p0[free], method="L-BFGS-B", bounds=[(lo[j], hi[j]) for j in free], options=dict(maxiter=300)); z = minimize(f, z.x, method="Powell", bounds=[(lo[j], hi[j]) for j in free], options=dict(maxiter=4000, xtol=1e-5, ftol=1e-10)); o = p0.copy(); o[free] = z.x; return o
def boot(d, r, kind, b, n=30):
    p = fit(d, r, kind, b); g = np.random.default_rng(2); q = []
    for _ in range(n): j = g.integers(0, len(d), len(d)); q.append(fit(d.iloc[j], r[j], kind, b, p))
    return p, np.std(q, axis=0)
if __name__ == "__main__":
    d = load(); print(d.kind.value_counts().to_dict(), "tentative bias known", d.zp.notna().mean().round(3)); m = sys.argv[1]
    if m == "sim":
        for kind in "DG":
            q = d[d.kind == kind].reset_index(drop=True)
            for cut in (.08, .05, .03):
                x = q[q.rel < cut].reset_index(drop=True); R = {0.: [], None: []}
                for s in range(8):
                    r = sim(x, s)
                    for b in R: R[b].append(fit(x, r, kind, b))
                o = []
                for b in R: v = 1000 * np.array([p[1] for p in R[b]]); o += ["b %s: Z %.1f +- %.1f, scatter of one run %.1f" % ("= 0" if b == 0 else "free", v.mean(), v.std() / 8 ** .5, v.std())]
                print(kind, "error below", cut, "n", len(x), "| true Z -30.0, ln s .0100 |", " | ".join(o), "| b %.2f, ln s %.4f" % tuple(np.mean([[p[2], p[0]] for p in R[None]], axis=0)), flush=True)
    if m == "sim2":
        d = load(.0999, True); print("wide", d.kind.value_counts().to_dict())
        for kind in "DG":
            q = d[d.kind == kind].reset_index(drop=True); R = {c: [] for c in (.08, .05, .03)}
            for s in range(8):
                x = sim(q, 100 + s, post=True)
                for c in R: y = x[x.rel < c].reset_index(drop=True); R[c].append([len(y)] + [1000 * fit(y, y.rr.values, kind, b)[1] for b in (0., None)])
            for c in R: v = np.array(R[c]); print(kind, "cuts after the noise, error below", c, "n %d | true Z -30 | b = 0: %.1f +- %.1f, one run %.1f | b free: %.1f +- %.1f, one run %.1f" % (v[:, 0].mean(), v[:, 1].mean(), v[:, 1].std() / 8 ** .5, v[:, 1].std(), v[:, 2].mean(), v[:, 2].std() / 8 ** .5, v[:, 2].std()), flush=True)
    if m in ("blind", "open"):
        r = real(d, m == "blind"); d["r"] = r; print("quantiles of r - median, giants", np.round(np.percentile(r[d.kind == "G"] - np.median(r[d.kind == "G"]), [1, 5, 16, 84, 95, 99]), 3), "dwarfs", np.round(np.percentile(r[d.kind == "D"] - np.median(r[d.kind == "D"]), [1, 5, 16, 84, 95, 99]), 3))
        def show(t, q, kind, n=20): p, e = boot(q, q.r.values, kind, 0., n); print(f"{t:44s} n {len(q):6d} Z {1000*p[1]:7.1f} +- {1000*e[1]:4.1f} | ln s {p[0]:.4f} +- {e[0]:.4f} | noise x {np.exp(p[3]):.2f} + {np.exp(p[4]):.3f} | tail {p[5]:.2f} x {p[6]:.2f} | light factor {p[7]:.2f} +- {e[7]:.2f}", flush=True); return p
        for kind in "GD":
            q = d[d.kind == kind].reset_index(drop=True)
            for c in (.08, .05, .03): show(f"{kind} error below {c}", q[q.rel < c].reset_index(drop=True), kind)
            for n, c, b in (("G mag", "g", [5, 9, 10, 11, 12, 13, 15]), ("period yr", "yr", [0, .1, .3, .8, 2, 3, 5]), ("wavenumber", "nueff", [1.2, 1.4, 1.45, 1.5, 1.7]), ("parallax", "parallax", [.3, .7, 1.2, 2.5, 5, 30]), ("ecliptic latitude", "ecl_lat", [-90, -45, 0, 45, 90])) if kind == "G" else (("G mag", "g", [5, 11, 12, 15]), ("period yr", "yr", [0, .3, .8, 5])):
                for a_, b_ in zip(b[:-1], b[1:]):
                    x = q[q[c].between(a_, b_)].reset_index(drop=True)
                    if len(x) > 150: show(f"{kind} {n} {a_} to {b_}", x, kind, 8)
