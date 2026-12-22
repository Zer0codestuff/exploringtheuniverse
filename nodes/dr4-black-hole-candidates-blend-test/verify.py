"""Re-derives the headline numbers from the tables in data/ with its own fitting code (numpy, scipy, dynesty).
python verify.py            maximum-likelihood table and evidences, about 7 minutes on 4 cores
python verify.py --boot 200 adds the parametric bootstrap of the no-companion model for ULENS-0521 and ULENS-0826
The tables hold transit-averaged Gaia DR4 epoch astrometry and G photometry (DataLink EPOCH_ASTROMETRY, EPOCH_PHOTOMETRY; transits flagged multipeak or blended dropped)
and OGLE-IV I photometry (Mroz et al. 2020). t in Julian years from J2017.5 TCB; pE, pN are parallax factors of Gaia (JPL Horizons) or Earth."""
import os, sys
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, pandas as pd
from scipy.optimize import least_squares
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"); SV = [0., .1, .2, .3, .4, .5, .65]; PRIOR = 200.   # mas, width of the companion-offset prior
def load(tag):
    r = lambda n: pd.read_csv(f"{H}/{tag}_{n}.csv") if os.path.exists(f"{H}/{tag}_{n}.csv") else None
    a = r("astrometry").sort_values("t").reset_index(drop=True); g = np.zeros(len(a), int); k = f = 0
    for i in range(1, len(a)):                                                                    # visits: gaps below 1.5 d, scan angle within 4 deg
        d = (a.scan_angle[i] - a.scan_angle[f] + np.pi) % (2 * np.pi) - np.pi
        if a.t[i] - a.t[i - 1] > .004 or abs(d) > .07: k += 1; f = i
        g[i] = k
    W = 1 / a.sigma.values ** 2; s = np.bincount(g, W); m = lambda y: np.bincount(g, W * y) / s; th = np.arctan2(m(np.sin(a.scan_angle)), m(np.cos(a.scan_angle)))
    V = dict(t=m(a.t), S=np.sin(th), C=np.cos(th), w=m(a.w), s=np.sqrt(1 / s), f=m(a.parallax_factor), E=m(a.pE), N=m(a.pN)); L = []
    for n in ("ogle_i", "gaia_g"):
        p = r(n)
        if p is not None: f = 10 ** (-.4 * (p.mag - p.mag.median())); L.append(dict(t=p.t.values, f=f.values, e=(f * .921034 * p.err).values, E=p.pE.values, N=p.pN.values))
    return V, L
def u(q, d):
    x = (d["t"] - q[0]) / np.exp(q[1]); pi = np.hypot(q[3], q[4]); s, c = q[3] / pi, q[4] / pi
    return x * s + q[2] * c - q[3] * 0 - pi * d["E"], x * c - q[2] * s - pi * d["N"]
def solve(q, V, L, mode, sg, sv):
    """mode none | offset | lens (light of the lens). Returns residuals, theta_E, error, source fraction in G, ln det term. The direction angle is that of the proper motion; (q3, q4) = piE vector."""
    R = []; fs = 1.
    for d in L:
        a, b = u(q, d); z = a * a + b * b; A = (z + 2) / np.sqrt(z * (z + 4)); X = np.c_[A, np.ones(len(A))] / d["e"][:, None]; y = d["f"] / d["e"]; c = np.linalg.lstsq(X, y, rcond=None)[0] if mode != "none" else None
        if c is None or c[1] < -.1 * abs(c.sum()) or c[0] <= 0: c = np.array([(X[:, 0] @ y) / (X[:, 0] @ X[:, 0]), 0.])
        R.append(y - X @ c); fs = c[0] / c.sum()
    a, b = u(q, V); z = a * a + b * b; A = (z + 2) / np.sqrt(z * (z + 4)); g = fs * A / (fs * A + max(1 - fs, 0)); al = V["S"] * a + V["C"] * b; e = np.sqrt(V["s"] ** 2 + sv ** 2)
    k = al / (z + 2) * g - (al * (1 - g) if mode == "lens" else 0); B = [V["S"], V["C"], V["f"], V["t"] * V["S"], V["t"] * V["C"]]; X5 = np.array(B).T / e[:, None]; Q = np.linalg.qr(X5)[0]; P = lambda y: y - Q @ (Q.T @ y); y = P(V["w"] / e); K = []
    if sg: K.append(P(k / e))
    if mode == "offset": K += [P(V["S"] * (1 - g) / e), P(V["C"] * (1 - g) / e)]
    if not K: return np.concatenate(R + [y]), 0., 0., fs, 0.
    K = np.array(K).T; M = K.T @ K; o = 1 if sg else 0
    if mode == "offset": M[o, o] += PRIOR ** -2; M[o + 1, o + 1] += PRIOR ** -2
    M[np.diag_indices(len(M))] += 1e-9; x = np.linalg.solve(M, K.T @ y); th = x[0] if sg else 0.
    if sg and th < 0: r = solve(q, V, L, mode, 0, sv); return r[0], 0., 1 / np.sqrt(M[0, 0]), fs, -.5 * np.linalg.slogdet(M)[1] - (2 * np.log(PRIOR) if mode == "offset" else 0)
    return np.concatenate(R + [y - K @ x]), th, np.sqrt(np.linalg.inv(M)[0, 0]) if sg else 0., fs, -.5 * np.linalg.slogdet(M)[1] - (2 * np.log(PRIOR) if mode == "offset" else 0)
def starts(q0): return [[q0[0], q0[1], s * abs(q0[2]), p * np.sin(f), p * np.cos(f)] for s in (1, -1) for f in np.arange(0, 6) * np.pi / 3 for p in (.05, .15)]
def fit(V, L, mode, sg, S, svs=SV):
    """-2 ln L minimised over the lens, the linear terms and the visit noise sv."""
    best = None; q = None
    for sv in svs:
        for s in (S if q is None else [q]):
            try: r = least_squares(lambda x: solve(x, V, L, mode, sg, sv)[0], s, x_scale=[.01, .05, .05, .03, .03], max_nfev=60)
            except (ValueError, np.linalg.LinAlgError): continue
            l = 2 * r.cost + np.log(V["s"] ** 2 + sv ** 2).sum()
            if best is None or l < best[0]: best = (l, r.x, sv)
        q = best[1]
    return best
def evidence(V, L, mode, q0, sv, scale, nlive=400):
    import dynesty
    lo = np.array([q0[0] - .25, q0[1] - 1, -2, -1, -1]); hi = np.array([q0[0] + .25, q0[1] + 1, 2, 1, 1]); n = [len(d["t"]) for d in L] + [len(V["t"])]; w = np.concatenate([np.full(a, 1 / b) for a, b in zip(n, scale)])
    def ll(q): r = solve(q, V, L, mode, 1, sv); return -.5 * ((r[0] * w) ** 2).sum() + r[4], np.array([r[1], r[2]])
    s = dynesty.NestedSampler(ll, lambda x: lo + x * (hi - lo), 5, nlive=nlive, sample="rwalk", walks=30, blob=True, rstate=np.random.default_rng(3)); s.run_nested(dlogz=.2, print_progress=False); r = s.results; p = np.exp(r.logwt - r.logz[-1]); g = np.random.default_rng(4); i = g.choice(len(p), 20000, p=p / p.sum()); th = np.abs(r.blob[i, 0] + g.normal(size=len(i)) * r.blob[i, 1])
    return r.logz[-1], th / 8.144 / np.hypot(r.samples[i, 3], r.samples[i, 4])
Q0 = {"0521": (-.305, np.log(.23), .6), "0826": (-.85, np.log(.295), .7), "0323": (.565, np.log(.33), .43), "0648": (-.3, np.log(.29), 1.06)}
def event(a):
    tag, n = a; q0 = Q0[tag]; O = []; print = lambda *x: O.append(" ".join(map(str, x)))
    V, L = load(tag); S = starts(q0); F = {(m, s): fit(V, L, m, s, S) for m in ("none", "offset", "lens") for s in (1, 0)}; print(f"\nULENS-{tag}: {len(V['t'])} visits, light curves {[len(d['t']) for d in L]}")
    for m in ("none", "offset", "lens"): l, q, sv = F[m, 1]; r = solve(q, V, L, m, 1, sv); print(f"  {m:6s} -2lnL {l:8.1f}  theta_E {r[1]:.2f} +- {r[2]:.2f} mas  piE {np.hypot(q[3], q[4]):.3f}  M {r[1] / 8.144 / np.hypot(q[3], q[4]):.2f}  source fraction {r[3]:.2f}  2lnLR(theta_E) {F[m, 0][0] - l:.1f}  sv {sv}")
    gain = F["none", 1][0] - F["offset", 1][0]; l, q, sv = F["offset", 1]; r = solve(q, V, L, "offset", 1, sv)[0]; nn = [len(d["t"]) for d in L] + [len(V["t"])]; c = np.split(r, np.cumsum(nn)[:-1]); sc = [max(1, np.sqrt((x ** 2).sum() / max(len(x) - k, 1))) for x, k in zip(c, [2] * len(L) + [8])]; print(f"  gain of an offset companion in -2lnL: {gain:.1f}"); Z = {}
    for m in ("none", "offset", "lens"): Z[m], M = evidence(V, L, m, F[m, 1][1], sv, sc); print(f"  {m:6s} lnZ {Z[m]:.1f}  M = {np.median(M):.2f} [{np.quantile(M, .16):.2f}, {np.quantile(M, .84):.2f}] Msun  P(M>3) {np.mean(M > 3):.3f}  P(M>5) {np.mean(M > 5):.3f}")
    print(f"  ln Bayes factor, offset companion against none: {Z['offset'] - Z['none']:.1f}")
    if n and tag in ("0521", "0826"):
        g = np.random.default_rng(0); l, q, sv = F["none", 1]; e = np.sqrt(V["s"] ** 2 + sv ** 2); G = []
        r = solve(q, V, L, "none", 1, sv)[0]; c = np.split(r, np.cumsum(nn)[:-1]); X5 = np.array([V["S"], V["C"], V["f"], V["t"] * V["S"], V["t"] * V["C"]]).T; mod = V["w"] - c[-1] * e
        for i in range(n):
            V2 = dict(V, w=mod + e * g.normal(size=len(e))); L2 = [dict(d, f=d["f"] - x * d["e"] + d["e"] * s_ * g.normal(size=len(x))) for d, x, s_ in zip(L, c, sc)]; T = [q, F["offset", 1][1]] + S[::4]; G.append(fit(V2, L2, "none", 1, T, SV[::2])[0] - fit(V2, L2, "offset", 1, T, SV[::2])[0])
        print(f"  bootstrap of the no-companion model: gain >= observed in {np.sum(np.array(G) >= gain)} of {n}, largest {max(G):.1f}")
    return "\n".join(O)
if __name__ == "__main__":
    import multiprocessing as mp
    n = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 0
    with mp.get_context("spawn").Pool(4) as p:
        for r in p.imap(event, [(t, n) for t in Q0]): print(r, flush=True)
