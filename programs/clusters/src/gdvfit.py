"""Round 9b: velocity spread of the thin and wide stream with the DESI floor (gdfloor.py) and with pairs of stars. gdvfit.py k n"""
import sys, numpy as np; A = sys.argv[1:]; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F
m = F.stars(); D0 = F.data(m); n = len(m); D0["bin"] = np.zeros(n, int); V = m.V_ERR.values; f = np.exp
def lnL(t, D, nb=1, each=False):
    """gdfit.lnL plus a share fb of pairs with extra velocity spread sb (km/s) in both parts of the stream; fb = 0 gives the frozen model"""
    x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); T = t[10:22].reshape(4, 3); oc = t[22:26]; fb, sb = D["fb"], D["sb"]; r = D["v"] - T[1] @ P; L0 = F.lnL(t, dict(D, v=T[1] @ P, ev=D["ev"] * 0 + 1e4), 1); w = np.exp(np.r_[0, t[0], t[1]]); w /= w.sum()
    pt, pc = F.lnL(t, dict(D, v=T[1] @ P, ev=D["ev"] * 0 + 1e4), 1, True); g = lambda r, s: np.exp(-.5 * (r / s)**2) / s / 2.50663
    def h(r, s0): s = np.sqrt(s0**2 + D["ev"]**2); return (1 - fb) * g(r, s) + fb * g(r, np.hypot(s, sb))
    # shares pt, pc were made with a flat velocity term 1/(1e4 sqrt(2 pi)); replace it by the real one
    c = 1e4 * 2.50663; v = L0 + np.log((1 - pt - pc).clip(0) + pt * c * h(r, f(t[3])) + pc * c * h(r - oc[1], f(t[7]))).sum(); return v if np.isfinite(v) else -1e12
base = F.lnL; mid = m.phi1.between(-40, -20).values; jobs = [(fl, fb, sel) for sel in ("all", "middle", "left", "right") for fl, fb in ((.5, 0), (1., 0), (1.65, 0), (2.2, 0), (1.65, .06))]
class G: pass
for i, (fl, fb, sel) in enumerate(jobs):
    if i % int(A[1]) != int(A[0]): continue
    k = dict(all=mid | True, middle=mid, left=m.phi1.values <= -40, right=m.phi1.values > -20)[sel]; D = {q: (v[k] if isinstance(v, np.ndarray) else v) for q, v in D0.items()}; D["ev"] = np.hypot(V[k], fl); D["fb"], D["sb"] = fb, 12.
    if fb: old = F.lnL; F.lnL = lambda t, D, nb=1, o=old: lnL2(t, D)
    if fb:
        def lnL2(t, D, o=base): F.lnL, s = base, F.lnL; v = lnL(t, D); F.lnL = s; return v
    S = F.summ(F.run(D, 1, 14000, i)); F.lnL = base; print("%-7s n %3d floor %.2f pairs %.2f | thin V %s across %s | wide V %s across %s" % (sel, k.sum(), fl, fb, S["thin_V"], S["thin_across0"], S["wide_V"], S["wide_across"]), flush=True)
