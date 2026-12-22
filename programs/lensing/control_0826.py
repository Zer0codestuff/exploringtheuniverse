"""Positive control: joint fit of GaiaDR4-ULENS-0826 (published 5.44 +0.82 -0.70 Msun, Kaczmarek et al. 2026)."""
import sys, os, numpy as np; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from gdr4 import epochs, fit
sid = int(sys.argv[1]) if len(sys.argv) > 1 else 4511290951726598656
a = epochs.fetch([sid])[sid]; ra, de = a.ra0.iloc[0], a.dec0.iloc[0]
b = epochs.load(sid); ph = epochs.load_phot(sid, a); print(len(b), len(ph), "G", ph.m.median(), "err", ph.e.median(), "t", ph.t.min(), ph.t.max())
ch5 = fit.linear(b, 1, jitter=0); print("5p chi2", ch5["chi2"], ch5["dof"], "7p", fit.linear(b, 2, jitter=0)["chi2"], "9p", fit.linear(b, 3, jitter=0)["chi2"])
r = fit.lens_fit(b, None, ra, de, nstart=40); print("astrometry only", {k: np.round(r[k], 4) for k in ("chi2", "t0", "tE", "u0", "thetaE", "thetaE_err", "piE", "M", "plxS")})
r = fit.lens_fit(b, ph, ra, de, nstart=40, pjit=0.01); print("joint", {k: np.round(r[k], 4) for k in ("chi2", "chi2_ast", "chi2_phot", "t0", "tE", "u0", "thetaE", "thetaE_err", "piE", "M", "DL", "plxS")})
m = fit.lens_mcmc(b, ph, ra, de, np.r_[r["q"], np.log(r["thetaE"])], pjit=0.01, nstep=2500)
for k in ("M", "DL"): print(k, np.percentile(m[k], [16, 50, 84]))
print("thetaE", np.percentile(np.exp(m["chain"][:, 5]), [16, 50, 84]), "piE", np.percentile(np.exp(m["chain"][:, 4]), [16, 50, 84]), "acc", m["acc"])
