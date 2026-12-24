"""Audit, step 4: how much of a deviation survives Gaia's pointing solution, on the real visits and real residuals. A deviation x * main is added to the epochs of the field that sees the planet; the pointing (cubic spline, given node spacing) is solved from these stars and
from a second field with the same number of undisturbed stars (or none = worst case), weights 1/s^2 as given or flat; the solved pointing is subtracted and the frozen-type fit run. 'roll': the pointing may also turn (across position times a second spline)."""
import sys; sys.path.insert(0, 'programs/lensing'); from jaudfit import *
def absorb(h, sig, kn, other=1., weight="s", roll=False, primaries=1., rg=None, phase=0., ccd=True):
    out = np.zeros(len(h)); p = h.pas.values; e = np.r_[0, np.where(np.diff(p))[0] + 1, len(p)]; T, AC = h.tc.values, h.ac.values / 1800
    w0 = 1 / np.hypot(h.s.values, .03) ** 2 if weight == "s" else np.ones(len(h)); use = h.chi0.values < 3
    if primaries < 1: use &= rg.random(len(h)) < primaries
    for a, b in zip(e[:-1], e[1:]):
        t = T[a:b]; m = use[a:b]
        if m.sum() < 8: continue
        k = np.arange(np.floor((t.min() - 25) / kn) - 4 + phase, np.ceil((t.max() + 25) / kn) + 5) * kn; DS = lambda dt: BSpline.design_matrix(t + dt, k, 3, extrapolate=True).toarray()
        CC = (np.arange(9) - 4) * 4.86 if ccd else np.zeros(1); LB_ = [DS(c) for c in CC]; B = sum(LB_) / len(LB_)
        if ccd and not roll:      # the star is measured on nine CCDs during 40 s: nine equations, and the published mean carries the mean of the pointing over them
            W = w0[a:b][m, None]; N = sum((q[m] * W).T @ q[m] for q in LB_) / 9; R = sum((q[m] * W).T @ sig[a:b][m] for q in LB_) / 9; N = N * (1 + other) + np.eye(len(N)) * 1e-6 * np.trace(N) / len(N); out[a:b] = B @ np.linalg.solve(N, R); continue
        if roll: B = np.c_[B, B * AC[a:b, None]]
        N = (B[m] * w0[a:b][m, None]).T @ B[m]; R = (B[m] * w0[a:b][m, None]).T @ sig[a:b][m]; N = N * (1 + other) + np.eye(len(N)) * 1e-6 * np.trace(N) / len(N); out[a:b] = B @ np.linalg.solve(N, R)
    return out
if __name__ == "__main__":
    d = load(); rg = np.random.default_rng(4)
    for k, n in ((1, "JUPITER"), (2, "SATURN")):
        x = d[d.planet == k].reset_index(drop=True); ia = np.where((x.b > 45) & (x.b < 3600) & (x.ac.abs() > 30) & (x.chi0 < 3))[0]; h = x.iloc[ia].reset_index(drop=True); b0 = fit(h, colsA(h), boot=2)[0]; print(n, "baseline %.4f" % (1 + b0[0]))
        ib = np.where((x.b > 60) & (x.b < 2400) & (x.ac.abs() > 35) & (x.chi0 < 4))[0]; hb = x.iloc[ib].reset_index(drop=True); bb = fit(hb, colsB(hb), kn=15., slope=2, boot=2)[0]
        V = [("30 s, second field", dict(kn=30.)), ("30 s, no second field", dict(kn=30., other=0.)), ("30 s, equal weights", dict(kn=30., weight="flat")), ("30 s, 10% of the stars", dict(kn=30., primaries=.1)), ("10 s, second field", dict(kn=10.)), ("10 s, no second field", dict(kn=10., other=0.)), ("5 s, second field", dict(kn=5.)), ("5 s, no second field", dict(kn=5., other=0.)), ("10 s, no smear over the CCDs", dict(kn=10., ccd=False))]
        for s in (.01, -.03):
            for nm, kw in V:
                if s < 0 and nm not in ("30 s, second field", "10 s, no second field"): continue
                sg = s * x.main.values; full = sg - absorb(x, sg, rg=rg, **kw); r = fit(h, colsA(h), y=h.y.values + full[ia], boot=2)[0]; q = fit(hb, colsB(hb), y=hb.y.values + full[ib], kn=15., slope=2, boot=2)[0]
                print(f"  deviation {100 * s:+.0f}% {nm:34s} recovered A {100 * (r[0] - b0[0]):+.3f}%  share {(r[0] - b0[0]) / s:.4f}   B {(q[0] - bb[0]) / s:.4f}", flush=True)
