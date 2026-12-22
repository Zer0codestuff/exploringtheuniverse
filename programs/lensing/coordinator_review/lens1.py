"""Coordinator check of the blind lens candidates: raw DataLink epochs, own deflection model (no lens light, no parallax), astrometry alone then photometry alone."""
import sys; sys.path.insert(0, ".")
import numpy as np
from scipy.optimize import minimize, least_squares
from gdr4 import epochs
for sid in (6054502667204629760, 4097487315379752576):
    raw = epochs.fetch([sid])[sid]; b = epochs.load(sid); b = b[b.s < 5].reset_index(drop=True); ph = epochs.load_phot(sid, raw)
    t = b.t.values; s, c = np.sin(b.th.values), np.cos(b.th.values); vis = np.unique(np.floor(t*365.25/2), return_inverse=True)[1]
    A0 = np.column_stack([s, c, s*t, c*t, b.fw.values, (b.fov == b.fov.max())*1.])
    # visit-level extra noise from the scatter of the no-lens fit is not used here: jitter is profiled per model
    def prof(extra, sg):
        A = A0 if extra is None else np.column_stack([A0, extra]); x = np.linalg.lstsq(A/sg[:, None], b.w.values/sg, rcond=None)[0]; r = (b.w.values-A@x)/sg; return r@r, x, r
    def defl(p):
        t0, ltE, u0 = p; tau = (t-t0)/np.exp(ltE); u2 = tau**2+u0**2; return np.column_stack([(s*tau+c*u0)/(u2+2), (c*tau-s*u0)/(u2+2)])   # two free amplitudes = theta_E and direction
    def nll(ex, jit): 
        sg = np.hypot(b.s.values, jit); q, x, r = prof(ex, sg); return q+2*np.log(sg).sum(), x, r
    J = np.array([0, .02, .05, .08, .12, .16, .2, .3, .45, .7]); n0 = min(nll(None, j)[0] for j in J); j0 = J[np.argmin([nll(None, j)[0] for j in J])]
    best = (1e9,)
    for sg_ in (1, -1):
        for t0 in np.arange(-2.8, 2.5, .08):
            for ltE in np.log([.05, .1, .2, .4]):
                for u0 in (.5, 1.5, 3, 5):
                    ex = defl((t0, ltE, sg_*u0)); v = nll(ex, .08)[0]
                    if v < best[0]: best = (v, (t0, ltE, sg_*u0))
    f = lambda p: nll(defl(p[:3]), abs(p[3]))[0]
    m = min((minimize(f, [*best[1], .08+.03*k], method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-5, fatol=1e-4)) for k in range(3)), key=lambda z: z.fun)
    x = nll(defl(m.x[:3]), abs(m.x[3]))[1]; thE = np.hypot(*x[-2:])
    print(f"\n{sid}: N={len(b)} visits={vis.max()+1} -2lnL none {n0:.1f} (jitter {j0}) lens {m.fun:.1f} gain {n0-m.fun:.1f} | t0={2017.5+m.x[0]:.3f} tE={365.25*np.exp(m.x[1]):.0f} d u0={m.x[2]:.2f} thetaE={thE:.2f} mas jitter={abs(m.x[3]):.3f}")
    # leave-one-visit-out
    g = []
    full = b.copy()
    for v in range(vis.max()+1):
        k = vis != v; sg0, sg1 = np.hypot(b.s.values, j0)[k], np.hypot(b.s.values, abs(m.x[3]))[k]; E = defl(m.x[:3])[k]; w = b.w.values[k]
        def l(A, sg): x_ = np.linalg.lstsq(A/sg[:, None], w/sg, rcond=None)[0]; r = (w-A@x_)/sg; return r@r+2*np.log(sg).sum()
        g.append(l(A0[k], sg0)-l(np.column_stack([A0[k], E]), sg1))
    k = int(np.argmin(g)); print(f"   leave one visit out: smallest gain {min(g):.1f} (visit at {2017.5+t[vis==k].mean():.3f})")
    # photometry
    p = ph; mag = p.m.values; tp = p.t.values; med = np.median(mag); 
    mu = lambda q: -2.5*np.log10((lambda u2: (u2+2)/np.sqrt(u2*(u2+4)))(((tp-q[0])/np.exp(q[1]))**2+q[2]**2))
    e = np.hypot(p.e.values, 1.4826*np.median(np.abs(np.diff(mag)))/1.414)
    pr = mu(m.x[:3]); W = 1/e**2; k_ = lambda y: (W*(mag-y)).sum()/W.sum(); c0 = (W*(mag-k_(0))**2).sum(); 
    D = np.column_stack([np.ones(len(mag)), pr])/e[:, None]; C = np.linalg.inv(D.T@D); a = C@D.T@(mag/e)
    print(f"   photometry N={len(mag)} scatter {1e3*np.median(e):.1f} mmag; chi2 constant {c0:.1f}; amplitude of the astrometry-only prediction {a[1]:.2f}+-{np.sqrt(C[1,1]):.2f} (peak {1e3*-pr.min():.1f} mmag)")
