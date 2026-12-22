"""Limit on a source at the LMC centre: likelihood profile, injection test, and how many near stars the HVS Survey stars would imply if the centre made them, for all masses and for the survey masses alone."""
import sys, numpy as np; sys.path[:0] = ["programs/dynamics"]
import lmcnew as X, lmcsim as L
s = L.Sim(); f = X.Fit(s); g = np.random.default_rng(6); T = np.vstack([f.D, f.S, f.B]); A = T / T.sum(1).clip(1e-9)[:, None]; EFF = X.EFF
def prof(h, t, nmax=120):
    def fit(n):
        w = np.full(len(T), h.sum() / len(T))
        for _ in range(700): w = w * (A @ (h / (w @ A + n * t).clip(1e-12)))
        m = w @ A + n * t; return 2 * (m - h * np.log(m.clip(1e-12))).sum()
    ns = np.r_[0, 1, 2, 3, np.arange(4, nmax, 2)]; F = []
    for n in ns:
        F.append(fit(n))
        if F[-1] > min(F) + 6: break
    F = np.array(F); i = F.argmin(); up = np.interp(F[i] + 2.71, F[i:], ns[i:len(F)]); return ns[i], up, F[0] - F[i]
for lo, hi, pw in ((500, 1200, -1), (400, 1500, -3), (437, 537, 0), (300, 700, 0)):
    n0 = 500000; o, sv = X.run(s, "centre", lo, hi, n0, g, pw=pw); H = X.hist(o).ravel(); H2 = X.hist(o[o.m.between(2.5, 4.2)]).ravel(); b, up, gain = prof(f.h.ravel(), H / H.sum()); need, need2 = 9.5 / len(sv) * H.sum() * EFF, 9.5 / len(sv) * H2.sum() * EFF; pr = g.gamma(9.5, 1, 40000) / 9.5
    print("central speeds %d to %d (v^%d): found %.0f, 95%% < %.1f; implied by 9.5 survey stars: %.0f (all masses), %.0f (2.5 to 4.2 Msun); chance that this hides under the limit %.4f, %.3f; share of the survey stars from the centre < %.1f of 9.5 (all masses), < %.1f (survey masses)" % (lo, hi, pw, b, up, need, need2, (pr * need < up).mean(), (pr * need2 < up).mean(), 9.5 * up / need, min(9.5, 9.5 * up / need2)), flush=True)
    if lo == 500:
        w, _, _ = f.fit(); m0 = w @ A
        for n in (0, 12, need): r = [prof(g.poisson(m0 + n * H / H.sum()).astype(float), H / H.sum()) for _ in range(20)]; print("   injected %.0f: found median %.0f (%.0f to %.0f), limit median %.1f, limit below the truth in %d of 20" % (n, *np.percentile([x[0] for x in r], [50, 5, 95]), np.median([x[1] for x in r]), sum(x[1] < n for x in r)), flush=True)
