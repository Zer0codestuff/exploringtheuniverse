"""Two velocity tests of the N-rich giants with limits fixed on cluster giants: (A) RVS gof > 2, M_G > -1.5; (B) SDSS visit scatter > 1 km/s, log g > 1.3. dr19rv4.py forecast | open"""
import sys, io, contextlib, numpy as np; sys.path[:0] = ["programs/clusters/src"]; from scipy.stats import poisson, gamma; mode = sys.argv[1]
import dr19rv2 as V
with contextlib.redirect_stdout(io.StringIO()): import dr19rv3 as W
RA, RB = .47, .57; r = V.S[(V.S.n_rich == 1) & (V.S.MG > -1.5)]; Q = W.S[(W.S.n_rich == 1) & (W.S.n_good_rvs >= 2) & (W.S.std_v_rad >= 0) & (W.S.logg > 1.3)]
def A(s): m, n, e = V.match(s, V.c, 2); return m, n, e
def B(s, k=8): D = ((W.X(s)[:, None] - W.X(W.c)[None]) ** 2).sum(-1); i = np.argsort(D, 1)[:, :k]; return len(s), int((s.std_v_rad > 1).sum()), (W.c.std_v_rad.values[i] > 1).mean(1).sum()
for nm, f in (("Ce <= 0.3", lambda s: s[s.ce_fe <= .3]), ("Ce <= 0.3, new sample", lambda s: s[(s.ce_fe <= .3) & (s["sample"] == "new")]), ("Ce <= 0.3, halo orbits", lambda s: s[(s.ce_fe <= .3) & (s.vphi < 100)]), ("Ce > 0.3", lambda s: s[s.ce_fe > .3])):
    (ma, na, ea), (mb, nb, eb) = A(f(r)), B(f(Q)); x = np.linspace(0, 1, 1001)
    if mode == "forecast": print(f"{nm:24s} A: {ma} stars, normal {ea:.1f}, x = 0.63 {ea*(1-.63*(1-RA)):.1f}, all escaped {ea*RA:.1f} | B: {mb} stars, normal {eb:.1f}, x = 0.63 {eb*(1-.63*(1-RB)):.1f}, all escaped {eb*RB:.1f}"); continue
    L = poisson.pmf(na, ea * (1 - x * (1 - RA))) * poisson.pmf(nb, eb * (1 - x * (1 - RB))); w = np.cumsum(L) / L.sum(); g = lambda n, e: f"{n} of {e:.1f}, ratio {n/e:.2f} ({gamma.ppf(.025,max(n,1e-9))/e:.2f} to {gamma.ppf(.975,n+1)/e:.2f})"; print(f"{nm:24s} A: {g(na, ea)} | B: {g(nb, eb)} | x 95% below {x[np.searchsorted(w,.95)]:.2f}; L(0.63)/L(0) {L[630]/L[0]:.2f}, L(1)/L(0) {L[-1]/L[0]:.2f}, L(0.17)/L(0) {L[170]/L[0]:.2f}")
if mode == "open": print("coordinator limits, all M_G"); [V.say(n, s, V.c) for n, s in (("Ce <= 0.3", V.S[(V.S.n_rich == 1) & (V.S.ce_fe <= .3)]), ("Ce <= 0.3, M_G > -1.5", r[r.ce_fe <= .3]), ("Ce > 0.3, M_G > -1.5", r[r.ce_fe > .3]))]
