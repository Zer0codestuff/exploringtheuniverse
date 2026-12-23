"""Joint fit of one event: Gaia epoch astrometry, Gaia G, ASAS-SN V and g (single exposures, every camera with its own source and blend flux), ZTF where present. Own piE, no published value used.
jointfit.py source_id t0_HJD' tE_d u0 [noground] [noastro]    ground files from data/lensing/auto/<source_id>/ (ground_auto.py get)
Geocentric frame at t0,par = the given t0 (pubfit.vec). Free: t0, tE, u0 (both signs), piN, piE (flat in both components), Gaia blend g = other light / source light >= 0 at the source position, one noise scale per series. Linear and marginalised: fluxes, five astrometric terms, theta_E (flat, >= 0). dynesty; prints both u0 signs with their weights."""
import sys, os, glob, numpy as np, pandas as pd, pubfit as F, ofit, ephem; from gdr4 import epochs, tap; from scipy.stats import norm, truncnorm
a = [x for x in sys.argv[1:] if x not in ("noground", "noastro", "nogaiag")]; sid = int(a[0]); t0, tE, u0 = F.yr(float(a[1])), float(a[2]) / 365.25, abs(float(a[3])); K = 8.144; o = f"data/lensing/auto/{sid}"
z = tap.tap(f"SELECT source_id,ra,dec FROM gaiadr4.gaia_source WHERE source_id={sid}").iloc[0]; ra, de = z.ra, z.dec; h = 1 / 365.25
fac = lambda t: np.array(ephem.factors(np.atleast_1d(t) * ephem.YR + ephem.TREF, ra, de)); c0, v0 = fac(t0), (fac(t0 + h) - fac(t0 - h)) / (2 * h); sun = lambda t: fac(t) - c0 - v0 * (np.atleast_1d(t) - t0)
def xy(q, t, d): te = np.exp(q[1]); p = np.hypot(q[3], q[4]) + 1e-12; nE, nN = q[4] / p, q[3] / p; tau = (t - q[0]) / te + q[3] * d[1] + q[4] * d[0]; b = q[2] - d[1] * q[4] + d[0] * q[3]; return -(tau * nE + b * nN), -(tau * nN - b * nE)
def amp(q, t, d): x, y = xy(q, t, d); u2 = x * x + y * y; return (u2 + 2) / np.sqrt(u2 * (u2 + 4)), x, y, u2
S = []                                                    # photometric series: name, t, flux, 1/err, sun
p = epochs.load_phot(sid); p = p[np.isfinite(p.m) & np.isfinite(p.e)]
def add(n, t, m, e):
    f = 10 ** (-.4 * (m - np.median(m))); S.append([n, t, f, 1 / (f * .921 * e), sun(t)])
if "nogaiag" not in sys.argv: add("Gaia G", p.t.values.astype(float), p.m.values.astype(float), np.hypot(p.e.values.astype(float), .003))
f = f"{o}/asn_{sid}.csv"
if "noground" not in sys.argv and os.path.exists(f):
    d = pd.read_csv(f, comment="#"); d = d[(d.quality == 0) & (d.detected == 1) & np.isfinite(d.mag) & np.isfinite(d.mag_err) & (d.mag_err > 0)]; d["t"] = (d.bjd - 2457936.875) / 365.25; er = next(c for c in ("mag_err", "mag_error", "magerr", "e_mag") if c in d)
    for (c, b), x in d.groupby(["camera", "band"]):
        if (np.abs(x.t - t0) < 2 * tE).sum() > 5: add(f"ASAS-SN {c} {b}", x.t.values, x.mag.values, np.hypot(x[er].values, .01))
A_ = F.data(sid); t, th, y, e, fw = A_; sA, cA = np.sin(th), np.cos(th); X5 = np.column_stack([sA, cA, fw, t * sA, t * cA]); dA = sun(t); NOA = "noastro" in sys.argv; SV = [0., .1, .2]
def linear(A, f, w):                                       # f = fs A + fb
    v = w * w; s0, s1, s2, y0, y1 = v.sum(), v @ A, v @ (A * A), v @ f, v @ (A * f); D = s0 * s2 - s1 * s1 + 1e-9 * s0 * s0; fs = (s0 * y1 - s1 * y0) / D; fb = (y0 - fs * s1) / s0; return (fs, fb), (f - fs * A - fb) * w
def phot(q, full=False):
    L, R = 0., []
    for i, (n, ts, fl, w, d) in enumerate(S):
        A = amp(q, ts, d)[0]
        if n == "Gaia G": B = (A + q[5]) / (1 + q[5]); k = (B * fl * w * w).sum() / (B * B * w * w).sum(); r = (fl - k * B) * w
        else: b, r = linear(A, fl, w);
        s = SC[i]; r = r / s; L += np.minimum(r * r, 16).sum(); R.append((n, len(r), r))
    return (L, R) if full else L
def astro(q, sv):
    A, x, yy, u2 = amp(q, t, dA); W = 1 / np.hypot(e, sv); D = (sA * x + cA * yy) / (u2 + 2) * A / (A + q[5]); Q, _ = np.linalg.qr(X5 * W[:, None]); r0 = y * W; r0 = r0 - Q @ (Q.T @ r0); D = D * W; D = D - Q @ (Q.T @ D); dd = D @ D; a = (D @ r0) / dd; return r0 @ r0, a, dd ** -.5
SC = np.ones(len(S)); lo = np.array([t0 - .1, np.log(tE) - .5, 0, -1.5, -1.5, 0.]); hi = np.array([t0 + .1, np.log(tE) + .5, 1., 1.5, 1.5, 2.]); lo[2], hi[2] = max(u0 / 3, .001), min(u0 * 3 + .02, 3)
from scipy.optimize import least_squares
def resid(z, sg):
    q = [z[0] * h + t0, z[1], sg * abs(z[2]), z[3], z[4], abs(z[5])]; return np.concatenate([r for _, _, r in phot(q, True)[1]])
def best(sg):
    B = None
    for pp in (.03, .3):
        for ph in np.arange(0, 6.2, .785):
            for g0 in (.02, .3):
                r = least_squares(resid, [0., np.log(tE), u0, pp * np.cos(ph), pp * np.sin(ph), g0], args=(sg,), x_scale=[.3, .03, .1 * u0, .1, .1, .1], loss="soft_l1", max_nfev=200)
                if B is None or r.cost < B.cost: B = r
    q = B.x; C = np.linalg.pinv(B.jac.T @ B.jac); return np.array([q[0] * h + t0, q[1], sg * abs(q[2]), q[3], q[4], abs(q[5])]), 2 * B.cost, np.sqrt(np.diag(C)) * [h, 1, 1, 1, 1, 1]
for it in range(3):
    b = min((best(s) for s in (1, -1)), key=lambda x: x[1]); L, R = phot(b[0], True); SC = SC * np.array([max(1.4826 * np.median(np.abs(r)), .3) for _, _, r in R])
L, R = phot(b[0], True); print(sid, "best light curve: t0 %.4f tE %.1f u0 %.4f piN %.3f piE %.3f g %.3f" % (b[0][0] + 2017.5, np.exp(b[0][1]) / h, *b[0][2:])); print("  series: " + "; ".join("%s n %d, error scale %.2f, within 2 tE %d" % (n, k, s, (np.abs(x[1] - b[0][0]) < 2 * np.exp(b[0][1])).sum()) for (n, k, _), s, x in zip(R, SC, S)), flush=True)
sv = min(SV + [.3, .5], key=lambda s: astro(b[0], s)[0] - 2 * np.log(1 / np.hypot(e, s)).sum() - (max(astro(b[0], s)[1], 0) / astro(b[0], s)[2]) ** 2)
def ll(q):
    L = -.5 * phot(q)
    if NOA: return L
    c, a, s = astro(q, sv); return L - .5 * c + .5 * (a / s) ** 2 + np.log(s) + norm.logcdf(a / s)
import dynesty; g = np.random.default_rng(4); out = []
for sg in (1, -1):
    q0, c_, e_ = best(sg); l0, h0 = q0 - 12 * e_, q0 + 12 * e_; l0[5] = max(l0[5], 0); h0[5] = max(h0[5], .05); l0[3:5] = np.maximum(l0[3:5], -3); h0[3:5] = np.minimum(h0[3:5], 3); V0 = np.log(h0 - l0).sum(); pt = lambda u: l0 + u * (h0 - l0); print('  u0 %s: light-curve chi2 %.1f at piN %.3f piE %.3f g %.2f' % ('+' if sg > 0 else '-', c_, *q0[3:]), flush=True); H = dynesty.NestedSampler(ll, pt, 6, nlive=400, sample="rslice", slices=6, rstate=np.random.default_rng(5)); H.run_nested(dlogz=.1, print_progress=False); r = H.results; Q = r.samples_equal(rstate=g); Q = Q[g.choice(len(Q), 3000)]; T = np.array([astro(q, sv)[1:] for q in Q]); thE = truncnorm.rvs(-T[:, 0] / T[:, 1], np.inf, T[:, 0], T[:, 1], random_state=1); pi = np.hypot(Q[:, 3], Q[:, 4]); out.append((r.logz[-1] + V0, Q, thE, pi)); f = lambda x: "%.3f (%.3f to %.3f)" % tuple(np.quantile(x, [.5, .16, .84]))
    print("  u0 %s: ln Z %.1f, light curve and positions, tE %s, |u0| %s, piN %s, piE %s, |piE| %s, g %s, theta_E %s, M %s, 5%% %.2f, 95%% %.2f" % ("+" if sg > 0 else "-", r.logz[-1] + V0, f(np.exp(Q[:, 1]) / h), f(np.abs(Q[:, 2])), f(Q[:, 3]), f(Q[:, 4]), f(pi), f(Q[:, 5]), f(thE), f(thE / K / pi), *np.quantile(thE / K / pi, [.05, .95])), flush=True)
w = np.exp(np.array([x[0] for x in out]) - max(x[0] for x in out)); w /= w.sum(); Mm = np.concatenate([g.choice(x[2] / K / x[3], int(30000 * k)) for x, k in zip(out, w)]); print("  both signs, weights %s: M %.2f (%.2f to %.2f), 5%% %.2f, 95%% %.2f, P(M>1.4) %.3f, P(M>2.3) %.3f; visit noise %.1f mas" % (w.round(2), *np.quantile(Mm, [.5, .16, .84, .05, .95]), (Mm > 1.4).mean(), (Mm > 2.3).mean(), sv)); np.savez(f"data/lensing/long/pub/joint_{sid}.npz", M=Mm, Q=out[0][1], Q2=out[1][1])
