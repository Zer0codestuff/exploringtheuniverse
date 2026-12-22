"""Simulated clusters for the line-of-sight test: orbit, tides, hidden dark mass; the same number of stars per radial bin and the same errors as the real velocity sample.
losmock.py NAME seeds   (MD = fixed dark mass, otherwise hidden choice)"""
import sys, os, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import dmmock as K, dmjeans as J, dmprof as M, losfit as F
from astropy.coordinates import SkyCoord, ICRS; import astropy.units as Un; from kin import GC
name = sys.argv[1]; q = M.T.loc[name]; O = "data/clusters/ocen/"; os.makedirs(O + "mock", exist_ok=True); rt = q.rJnow; rg = J.rg
if not os.path.exists(O + f"pn_{name}.json"): d, _ = M.load(name, 17.); json.dump(list(J.density(d, q)[0]), open(O + f"pn_{name}.json", "w"))
pn = json.load(open(O + f"pn_{name}.json")); real = pd.read_parquet(O + f"los_{name}.parquet", columns=["r", "e", "v", "member", "var"]); real = real[real.member & ~real["var"] & (real.e < 4) & (real.v.abs() < 40)].drop(columns="v"); nb = np.histogram(real.r, F.EDGE)[0]
for seed in map(int, sys.argv[2].split(",")):
    r = np.random.default_rng(seed + 7000); md = float(os.environ["MD"]) if "MD" in os.environ else float(r.choice([0, 0, 2e5, 4e5, 8e5])); Ms = q.M * r.uniform(.8, 1.0); mc = r.uniform(0, 1.5e5); n = int(os.environ.get("N", 90000)); T, dt = float(os.environ.get("TT", 2000)), .1; cut = 1.2 * q.rJperi
    Me = Ms * J.mstar(q, pn, np.exp(r.normal(0, .08)), rt) + mc + md * (np.minimum(rg, cut) / 50) ** 2; v = J.nu(pn, rg, rt); y = v * rg ** 2; c = np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(rg))]; c /= c[-1]; lo = 0.; R = np.interp(r.uniform(lo, 1, size=n), c, rg)
    g = J.G * Me / rg ** 2; b0 = r.uniform(-.3, .5); ra = 3 * q.rhm; be = b0 * rg ** 2 / (rg ** 2 + ra ** 2); I = (rg ** 2 + ra ** 2) ** b0; z = v * g * I; s2 = np.r_[np.cumsum((.5 * (z[1:] + z[:-1]) * np.diff(rg))[::-1])[::-1], 0] / v.clip(1e-30) / I
    sr = np.sqrt(np.interp(R, rg, s2)); st = sr * np.sqrt(1 - np.interp(R, rg, be)); e = r.normal(size=(n, 3)); e /= np.linalg.norm(e, axis=1)[:, None]; w = r.normal(size=(n, 3)); w -= (w * e).sum(1)[:, None] * e; Vv = w * st[:, None] + e * (r.normal(size=n) * sr)[:, None]
    phi = -np.r_[np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(rg))[::-1])[::-1], 0]; ve = np.sqrt(-2 * (np.interp(R, rg, phi) - np.interp(rt, rg, phi)).clip(max=0)); sp = np.linalg.norm(Vv, axis=1); Vv *= np.minimum(1, .95 * ve / sp)[:, None]
    a, b = J.LG[0] + np.log(1e-3), J.LG[1] - J.LG[0]; c0, u0 = K.frame(q); ns = int(T / dt); C, W = c0.copy(), -u0.copy(); X = np.zeros((1, 3)) + 50; K.run(X, X * 0, C, W, Me, a, b, ns, dt, 0.); W = -W; X = C + e * R[:, None] * 1e-3; V = W + Vv; K.run(X, V, C, W, Me, a, b, ns, dt, 0.); err = np.linalg.norm(C - c0) * 1e3
    X = X - C + c0; V = V - W + u0; s = SkyCoord(x=X[:, 0] * Un.kpc, y=X[:, 1] * Un.kpc, z=X[:, 2] * Un.kpc, v_x=V[:, 0] * Un.km / Un.s, v_y=V[:, 1] * Un.km / Un.s, v_z=V[:, 2] * Un.km / Un.s, frame=GC).transform_to(ICRS())
    a0, d0 = np.radians(q.ra), np.radians(q.dec); A, B = s.ra.rad, s.dec.rad; tr = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1)); E, No, Ro = tr(a0, d0); P = tr(A, B)[2]
    bulk = M.KM * q.D * (q.pmra * E + q.pmdec * No) + q.rv * Ro; vlos = s.radial_velocity.to_value("km/s"); rr = np.arctan2(np.hypot(P @ E, P @ No), P @ Ro) * q.D * 1e3; o = pd.DataFrame(dict(r=rr, ph=np.arctan2(P @ E, P @ No), v=vlos - P @ bulk)); o["r3"] = np.linalg.norm(X - c0, axis=1) * 1e3
    # proper motion sample: errors of real stars at similar radius, hidden error factor
    if "PMD" not in globals(): PMD, _ = M.load(name, 18.); PMD = PMD[PMD.r > 12].sort_values("r")
    a_ = pd.DataFrame(dict(ra=s.ra.deg, dec=s.dec.deg, pmra=s.pm_ra_cosdec.to_value(Un.mas / Un.yr), pmdec=s.pm_dec.to_value(Un.mas / Un.yr), r=rr)); a_ = a_[a_.r.between(12.5, 96)]; nreal = PMD.r.between(28, 75).sum(); a_ = a_.sample(frac=min(1, nreal / a_.r.between(28, 75).sum()), random_state=seed); j = np.clip(np.searchsorted(PMD.r.values, a_.r.values) + r.integers(-40, 40, len(a_)), 0, len(PMD) - 1)
    for x in ("pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag"): a_[x] = PMD[x].values[j]
    kt = r.uniform(1.05, 2.3); L = r.normal(size=(len(a_), 2)); rho = a_.pmra_pmdec_corr.values; a_["pmra"] += kt * a_.pmra_error * L[:, 0]; a_["pmdec"] += kt * a_.pmdec_error * (rho * L[:, 0] + np.sqrt(1 - rho ** 2) * L[:, 1]); K.polar(a_, q).to_parquet(O + f"mock/{name}_{seed}_pm.parquet")
    # membership by proper motion as in the real sample is always passed by these stars except runaways
    o = o[(np.abs(o.v) < 60)]; Q = []
    for i in range(len(nb)):
        h = o[o.r.between(F.EDGE[i], F.EDGE[i + 1])]; k = real[real.r.between(F.EDGE[i], F.EDGE[i + 1])]
        if nb[i]: Q.append(h.sample(nb[i], replace=len(h) < nb[i], random_state=seed).assign(e=k.e.values, pool=len(h)))
    Q = pd.concat(Q); Q["v"] += r.normal(size=len(Q)) * Q.e; Q.to_parquet(O + f"mock/{name}_{seed}.parquet"); json.dump(dict(Md50=md, Ms=Ms, mc=mc, b0=b0, back_pc=err, k=kt), open(O + f"mock/{name}_{seed}.key", "w")); print(seed, name, "stars", len(Q), "pools", Q.groupby(np.digitize(Q.r, F.EDGE)).pool.first().tolist(), "orbit closes to %.3f pc" % err, flush=True)
