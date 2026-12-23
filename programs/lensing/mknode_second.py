"""Builds nodes/second-pass-microlensing-dr4 (data tables and verify.py) from data/lensing/auto/<id>/ and the test code of the first node."""
import os, re, pandas as pd, numpy as np
N0, N = "nodes/position-led-microlensing-dr4/", "nodes/second-pass-microlensing-dr4/"; os.makedirs(N + "data", exist_ok=True)
S = {6094197820076279936: (-1.684, .238, .08, .36), 2073925602873279616: (.141, .06, .07, 1.), 4201161465044088576: (.434, .082, 1.91, 1.5), 3080710501610459776: (1.205, .142, .78, .5), 4050585104314985600: (.644, .137, 1.25, .22)}
APP = {6094197820076279936: -1.684, 2073925602873279616: .141, 4201161465044088576: .2825, 3080710501610459776: 1.205, 4050585104314985600: .616}
T = {f: pd.concat([pd.read_csv(f"data/lensing/auto/{s}/{f}") for s in S], ignore_index=True) for f in ("astrometry.csv", "gaia_g.csv", "ground.csv.gz", "ground_series.csv")}
for f, t in T.items(): t.to_csv(N + "data/" + f, index=False)
q = pd.concat([pd.read_csv(f"data/lensing/auto/{s}/stars.csv").query("source_id==@s") for s in S]).drop_duplicates("source_id").set_index("source_id"); print(q[["ra", "dec", "gm", "col"]])
v = open(N0 + "verify.py").read(); i, j = v.index("START = {"), v.index("def sun("); v = v[:i] + "START = %r\n" % S + v[j:]; i, j = v.index("POS = {"), v.index("def u(q, t"); v = v[:i] + "POS = %r\n" % {s: (round(q.ra[s], 6), round(q.dec[s], 6)) for s in S} + "APP = %r          # apparent peak, reference time of the joint fit\n" % APP + v[j:]
i, j = v.index("KNOWN = ("), v.index("def known("); v = v[:i] + v[j:]; i = v.index("def table("); v = v[:i]
v = v.replace('Einstein radius of one DR4 table event refitted here from raw epochs (positions + G), beside the table\'s own value. d: row of gaiadr4.vari_microlensing joined with the position, fetched below.', 'Einstein radius refitted from raw epochs downloaded now (positions + G, blending free): checks the tables in data/. d: start values.')
i = v.index('c = (r ** 2).sum() / (len(t) - 6); return "| %d'); v = v[:i] + 'c = (r ** 2).sum() / (len(t) - 6); return "%d  fresh epochs: theta_E %.2f +- %.2f mas (source share of the light %.2f), position chi2 %.0f for %d visits" % (s, b[-1], np.linalg.inv(X.T @ X)[-1, -1] ** .5 * max(c, 1) ** .5, fs(best.x), (r ** 2).sum(), len(t))\n'
v += '''def joint(k):
    """Step 3: Gaia positions, Gaia G and the ground-based nights fitted together (every camera with free source and blend flux). blend = 0: all light in Gaia's G is the lensed star; blend = 1: free share g = other light / star, 0 to 3. Geocentric frame at the apparent peak."""
    import dynesty
    s, blend = k; a, g = a_[a_.source_id == s], g_[g_.source_id == s]; tr = APP[s]; h = 1 / 365.25; F0 = lambda x: np.array(sun(np.atleast_1d(x), *POS[s])); c0, v0 = F0(tr), (F0(tr + h) - F0(tr - h)) / (2 * h); rel = lambda x: F0(x) - c0 - v0 * (np.atleast_1d(x) - tr)
    t, S, C, w, e = a.t.values, np.sin(a.scan_angle.values), np.cos(a.scan_angle.values), a.w.values, a.sigma.values; X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]) / e[:, None]; Qr, _ = np.linalg.qr(X5); y0 = w / e; y0 = y0 - Qr @ (Qr.T @ y0); da = rel(t); D = [("G", g.t.values, g.mag.values, np.hypot(g.err.values, .003), rel(g.t.values))]
    for (lab, cam), z in z_[z_.source_id == s].groupby(["series", "camera"]):
        z = z[np.isfinite(z.star) & (np.abs(z.t - tr) < 2.)]
        if (np.abs(z.t - tr) < 2 * START[s][1]).sum() > 5: D.append((lab, z.t.values, z.star.values / 1e3, .05 / np.sqrt(np.minimum(z.n.values, 4.)), rel(z.t.values)))
    def xy(q, x, d): p = np.hypot(q[3], q[4]) + 1e-12; nE, nN = q[4] / p, q[3] / p; ta = (x - tr - q[0] * h) / np.exp(q[1]) + q[3] * d[1] + q[4] * d[0]; b = q[2] - d[1] * q[4] + d[0] * q[3]; X, Y = -(ta * nE + b * nN), -(ta * nN - b * nE); r2 = X * X + Y * Y; return X, Y, r2, (r2 + 2) / np.sqrt(r2 * (r2 + 4))
    sc = np.ones(len(D)); bl = lambda q: abs(q[5]) if blend else 0.
    def ph(q):
        o = []
        for i, (lab, x, m, em, d) in enumerate(D):
            A = xy(q, x, d)[3]; f = 10 ** (-.4 * (m - np.median(m))); W = 1 / (f * .921 * em * sc[i])
            if lab == "G": B = (A + bl(q)) / (1 + bl(q)); o.append((f - B * (B * f * W * W).sum() / (B * B * W * W).sum()) * W)
            else: M = np.column_stack([A, np.ones(len(A))]) * W[:, None]; N_ = M.T @ M; o.append(f * W - M @ np.linalg.solve(N_ + 1e-9 * np.eye(2) * np.trace(N_), M.T @ (f * W)))
        return o
    def pos(q): X, Y, r2, A = xy(q, t, da); d = (S * X + C * Y) / (r2 + 2) * A / (A + bl(q)) / e; d = d - Qr @ (Qr.T @ d); n = d @ d; return y0 @ d / n, n ** -.5
    full = lambda q: np.concatenate([np.clip(np.concatenate(ph(q)), -6, 6), [min(pos(q)[0] / pos(q)[1], 0.)], y0 - 0 * y0]); best = None
    for rd in range(3):
        L = [best.x] if rd else [[0., np.log(START[s][1]) + dl, sg * u0, p * np.cos(x), p * np.sin(x), .1] for sg in (1, -1) for p in (.1, .6, 1.8) for x in np.arange(0, 6.2, .785) for dl in (0., .5) for u0 in (.1, .5, 1.2)]; best = None
        for q0 in L:
            r = least_squares(lambda q: np.concatenate(ph(q)), q0, x_scale=[1, .1, .1, .1, .1, .1], loss="soft_l1", max_nfev=80)
            if best is None or r.cost < best.cost: best = r
        sc = sc * np.array([max(1.4826 * np.median(np.abs(x)), .2) for x in ph(best.x)])
    OUT = []
    for sg in (1, -1):
        L = [r for r in (least_squares(lambda q: np.concatenate(ph(q)), [best.x[0], best.x[1], sg * abs(best.x[2]), p * np.cos(x), p * np.sin(x), best.x[5]], x_scale=[1, .1, .1, .1, .1, .1], loss="soft_l1", max_nfev=120) for p in (.1, .6, 1.8) for x in np.arange(0, 6.2, .785)) if r.x[2] * sg > 0]
        if not L: continue
        r = min(L, key=lambda r: r.cost); cv = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac))); lo, hi = r.x - 10 * cv, r.x + 10 * cv; lo[2], hi[2] = (max(lo[2], 0), hi[2]) if sg > 0 else (lo[2], min(hi[2], 0)); lo[3:5] = np.maximum(lo[3:5], -4); hi[3:5] = np.minimum(hi[3:5], 4); lo[1] = max(lo[1], np.log(.01)); hi[1] = min(hi[1], np.log(3.)); lo[5], hi[5] = 0., 3.; nd = 6 if blend else 5
        def ll(x): q = np.r_[x, 0.][:6]; th, se = pos(q); return -.5 * sum(np.minimum(z * z, 16).sum() for z in ph(q)) + .5 * (th / se) ** 2 + np.log(se) - (0 if th > 0 else .5 * (th / se) ** 2 + 3.), np.array([th, se])
        n = dynesty.NestedSampler(ll, lambda x: lo[:nd] + x * (hi - lo)[:nd], nd, nlive=300, sample="rslice", slices=5, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.2, print_progress=False); R = n.results; OUT.append((R.logz[-1] + np.log((hi - lo)[:nd]).sum(), R))
    lz = np.array([x[0] for x in OUT]); pz = np.exp(lz - lz.max()); pz /= pz.sum(); rg = np.random.default_rng(2); Q, B = [], []
    for z, (_, R) in zip(pz, OUT): p = np.exp(R.logwt - R.logz[-1]); i = rg.choice(len(p), int(round(8000 * z)), p=p / p.sum()); Q.append(R.samples[i]); B.append(R.blob[i])
    Q, B = np.concatenate(Q), np.concatenate(B); th = np.abs(B[:, 0] + B[:, 1] * rg.normal(size=len(B))); pi = np.hypot(Q[:, 3], Q[:, 4]); f = lambda x: "%.2f (%.2f to %.2f)" % tuple(np.quantile(x, [.5, .16, .84]))
    return "%d  %-15s peak %.3f, tE %s d, |u0| %s, piE %s, theta_E %s mas, mass %s solar (95%%: %.2f to %.2f)%s" % (s, "blending free:" if blend else "no blending:", 2017.5 + tr + np.median(Q[:, 0]) * h, f(np.exp(Q[:, 1]) / h), f(np.abs(Q[:, 2])), f(pi), f(th), f(th / 8.144 / pi), *np.quantile(th / 8.144 / pi, [.025, .975]), ", g %s" % f(Q[:, 5]) if blend else "")
if __name__ == "__main__":
    N_ = [int(v) for v in sys.argv[1:] if v.isdigit()] or list(START); P_ = 1 if "one" in sys.argv else 3
    with mp.get_context("spawn").Pool(P_) as p:
        if "joint" not in sys.argv:
            print("Steps 1 and 2: Gaia alone, and its forecast against the ground-based data", flush=True)
            for x in p.imap(job, N_): print(x, flush=True)
        print("\\nStep 3: everything together", flush=True)
        for x in p.imap(joint, [(s, b) for s in N_ for b in (0, 1)]): print(x, flush=True)
        if "joint" not in sys.argv:
            print("\\nStep 4: Einstein radius from epochs downloaded now", flush=True)
            for x in p.imap(known, [dict(source_id=s, ra=POS[s][0], dec=POS[s][1], paczynski0_tmax=(START[s][0] + 7.5) * 365.25, paczynski0_te=START[s][1] * 365.25, paczynski0_u0=START[s][2]) for s in N_]): print(x, flush=True)
'''
open(N + "verify.py", "w").write(v)
