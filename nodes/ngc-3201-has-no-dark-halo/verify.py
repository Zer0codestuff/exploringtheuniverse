"""Re-derive the headline numbers of this node from public Gaia DR4 data. Needs numpy, scipy, pandas, pyarrow, fsspec, aiohttp, healpy, numba, emcee, requests.
 default (about 5 minutes): downloads the stars around NGC 3201 from the public bulk files, measures the speed profile, fits stars alone and stars plus dark matter, and compares with the simulated clusters.  --full: all clusters of the table."""
import os, sys, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); import dmprof as M, dmjeans as J
K = pd.read_csv(H + "/mocks.csv"); a = K[K.cluster == "NGC_3201"]; f = np.sqrt((((a.fitted - a.true) / a.error) ** 2).mean())
print("1. simulated clusters like NGC 3201 (thousand Msun of dark mass inside 50 pc)"); print("   true  ", a.true.tolist()); print("   fitted", a.fitted.tolist()); print("   mean pull %.2f, scatter %.2f times the formal error" % (((a.fitted - a.true) / a.error).mean(), f))
lim = a.fitted.clip(lower=0) + 1.645 * f * a.error; print("   95 percent limits below the truth: %d of %d with formal errors, %d with enlarged errors" % (((a.fitted.clip(lower=0) + 1.645 * a.error) < a.true).sum(), len(a), (lim < a.true).sum()))
S = pd.read_csv(H + "/sample.csv").set_index("cluster")
for t, w in (("all wide-orbit clusters", S[S.group == "wide"]), ("without 47 Tuc", S[(S.group == "wide") & (S.index != "NGC_104")])): print("   mean dark mass from the table, %s: %.0f +- %.0f" % (t, (w.dark / w.error ** 2).sum() / (1 / w.error ** 2).sum(), (1 / w.error ** 2).sum() ** -.5))
for n in (S.index if "--full" in sys.argv else ["NGC_3201"]):
    d, q = M.load(n, 18.); O, p, tab, pn = J.run(n, data=(d, q), verbose=False, steps=2500); D = O["darkfree"]["Md50"]; m, e = D[2] / 1e3, (D[3] - D[1]) / 2e3; e *= max(f, 1)
    print(f"2. {n}: {len(d)} stars"); print("   radius [pc]            ", p.r.round(0).astype(int).tolist()); print("   speed spread [km/s]    ", np.sqrt((p.sr ** 2 + p.st ** 2) / 2).round(2).tolist()); print("   error                  ", (np.hypot(p.sr * p.esr, p.st * p.est) / np.sqrt(2 * (p.sr ** 2 + p.st ** 2))).round(2).tolist())
    print("   stars alone: chi2 %.1f for %d values, %.2e Msun | dark mass inside 50 pc %.0f +- %.0f thousand Msun (errors enlarged by the simulations), 95 percent limit %.0f | table %.0f +- %.0f" % (O["stars"]["chi2"], O["ndata"], O["stars"]["M"][1], m, e, max(m, 0) + 1.645 * e, S.dark[n], S.error[n]))
    if n == "NGC_3201": lim = max(m, 0) + 1.645 * e
print("3. mass of a dark halo inside 50 pc [thousand Msun], NFW profile, concentration 3.5, before any loss to tides (limit for NGC 3201: %.0f)" % lim)
def nfw(m, z, c=3.5, r=50.): h = (67.7e-6) ** 2 * (.31 * (1 + z) ** 3 + .69); R = (3 * m / (800 * np.pi * 3 * h / (8 * np.pi * 4.30091e-3))) ** (1 / 3); u = lambda x: np.log(1 + x) - x / (1 + x); return m * u(r / R * c) / u(c)
for m in (1e6, 1e7, 1e8): print("   halo of %.0e Msun: formed at z = 3, 6, 10: %s" % (m, [round(nfw(m, z) / 1e3) for z in (3, 6, 10)]))

J = pd.read_csv(H + "/omega_cen_joint.csv"); from scipy.stats import norm; g = J.groupby("hidden_dark_mass_1e3").fitted_1e3.agg(["mean", "std"]); x = np.arange(0, 801, 5); mu, sd = np.interp(x, g.index, g["mean"]), np.maximum(np.interp(x, g.index, g["std"]), 137); lim = lambda v: x[np.flatnonzero(norm.cdf((v - mu) / sd) < .05)[0]]
print("4. omega Centauri, velocities along the line of sight and on the sky together (fits of simulated clusters from the table): fitted without dark mass %.0f to %.0f, with 400 hidden %.0f to %.0f; real cluster 50: chance %.3f if 420 were there, limit %d; limit of a typical dark-free cluster %d" % (*J[J.hidden_dark_mass_1e3 == 0].fitted_1e3.agg(["min", "max"]), *J[J.hidden_dark_mass_1e3 == 400].fitted_1e3.agg(["min", "max"]), norm.cdf((50 - np.interp(420, x, mu)) / np.interp(420, x, sd)), lim(50), lim(233)))
