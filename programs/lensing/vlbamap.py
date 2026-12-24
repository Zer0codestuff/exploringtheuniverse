"""Is there a second radio core at the place of B? Public VLBA visibilities (astrogeo.org, BP192F9, 30 May 2016): subtract the clean model of the core, search the residual visibilities within 6 mas of the predicted place, compare with random places and with injected cores.
Bandwidth smearing (32 MHz per IF) and time averaging are applied to the model of an off-axis core. usage: vlbamap.py <east mas> <north mas of B from the core> [expected flux ratio]"""
import sys, glob, numpy as np; from astropy.io import fits
E, N = map(float, sys.argv[1:3]); fr = float(sys.argv[3]) if len(sys.argv) > 3 else .2; mas = np.pi / 180 / 3.6e6
for f in sorted(glob.glob("data/lensing/qso/vlbi/J0111*vis.fits")):
    h = fits.open(f); g = h[0].data; H = h[0].header; P = [H[f"PTYPE{i}"] for i in range(1, H["PCOUNT"] + 1)]; ff = H["CRVAL4"] + np.array(h[1].data["IF FREQ"]).ravel(); bw = abs(np.array(h[1].data["TOTAL BANDWIDTH"]).ravel())
    u, v = [np.array(g.par(P.index([p for p in P if p.startswith(k)][0])), float) for k in ("UU", "VV")]; t = np.array(g.par([p for p in P if p.startswith("DATE")][0]), float)
    if len([p for p in P if p.startswith("DATE")]) > 1: t = t + np.array(g.par(P.index("_DATE") if "_DATE" in P else len(P) - 1), float) * 0
    it = np.array(g.par("INTTIM"), float) if "INTTIM" in P else np.full(len(u), 30.); d = np.array(g.data).reshape(len(u), -1, 3) if g.data.ndim < 7 else np.array(g.data)[:, 0, 0, :, 0, 0, :]; V = d[..., 0] + 1j * d[..., 1]; W = np.maximum(d[..., 2], 0)
    U, VV = u[:, None] * ff, v[:, None] * ff; m = fits.open(f.replace("vis", "map")); c = m[1].data; M = sum(a * np.exp(2j * np.pi * (U * np.radians(x) + VV * np.radians(y))) for a, x, y in zip(c["FLUX"], c["DELTAX"], c["DELTAY"])); R = V - M; k = W > 0
    dec = np.radians(H["CRVAL7"]); om = 7.292e-5; w = np.zeros_like(u)      # rate of the delay: bounded with |uv| (earth rotation)
    def core(e, n, sm=True):
        tau = u * e * mas + v * n * mas; s = np.sinc(tau[:, None] * bw) if sm else 1; rate = om * np.hypot(u, v) * np.hypot(e, n) * mas; s = s * np.sinc((rate * it)[:, None] * ff) if sm else s; return s * np.exp(2j * np.pi * tau[:, None] * ff)
    def flux(R, e, n): T = core(e, n); return (W * (R * T.conj()).real).sum() / (W * abs(T) ** 2).sum(), (W * abs(T) ** 2).sum()
    bl = np.hypot(U, VV)[k] / 1e6; core0 = (W * (V * M.conj()).real).sum() / (W * abs(M) ** 2).sum() * c["FLUX"].sum()
    grid = [(a, b) for a in np.arange(-6, 6.1, .5) for b in np.arange(-6, 6.1, .5)]; look = lambda R, e, n: max(flux(R, e + a, n + b)[0] for a, b in grid)
    rg = np.random.default_rng(1); th = rg.uniform(0, 2 * np.pi, 60); Z = [look(R, 219 * np.sin(q), 219 * np.cos(q)) for q in th]; b = look(R, E, N); S = fr * core0; inj = [look(R + S * core(219 * np.sin(q), 219 * np.cos(q)), 219 * np.sin(q), 219 * np.cos(q)) for q in th[:20]]
    low = [];
    for x in np.arange(.005, .4, .005):
        if np.mean([look(R + x * core0 * core(219 * np.sin(q), 219 * np.cos(q)), 219 * np.sin(q), 219 * np.cos(q)) > max(np.percentile(Z, 95), b) for q in th[:20]]) >= .95: low = x; break
    print(f.split("/")[-1], "visibilities", k.sum(), "integration s", np.percentile(it, [5, 50, 95]).round(0), "baselines Mlambda", np.percentile(bl, [5, 50, 95]).round(0), "smearing at B: mean", (W * abs(core(E, N))).sum() / W.sum()); print("  core total", round(core0 * 1e3, 1), "mJy; brightest within 6 mas of B", round(b * 1e3, 2), "mJy; same search at 60 other angles: median", round(np.median(Z) * 1e3, 2), "max", round(max(Z) * 1e3, 2), "; injected", round(S * 1e3, 1), "mJy found as", np.round(np.percentile(inj, [0, 50, 100]) * 1e3, 1), "; 95% limit on B / core =", low, "=", round(low * core0 * 1e3, 2) if low else None, "mJy")
