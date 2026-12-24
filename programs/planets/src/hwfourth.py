"""Is the hot light of 312030271703261440 a FOURTH star, unresolved, at 40 to 600 mas (7 to 100 au)? Raw Gaia windows (1D, G = 15.8, 614 windows) fitted with one star plus a second, fixed point of the same shape.
Per window: counts = A [(1-f) L(x-x0) + f L(x-x0-D cos(theta-PA))] + b, linear in A, x0 shift, f A, b. f averaged over windows for each (rho, PA). Null: the same map for 60 reference stars of similar brightness. Injection: f = 0.07 in the same windows.  -> out/hwfourth.txt, data/planets/hwd/fourth.npz"""
import os, sys, re, numpy as np, pandas as pd; from multiprocessing import Pool
src = open('programs/planets/src/candwin.py').read(); sys.argv = ['x', 'fit']; exec(src[:src.index("if act == 'learn':")]); z_ = np.load(TP); tables(z_['C'].astype('f8')); GOOD = abs(z_['C']).sum(1) > 0
S = 312030271703261440; RHO = np.array([30, 40, 50, 60, 75, 90, 120, 150, 200, 250, 300, 400, 500, 600.]); PA = np.radians(np.arange(0, 360, 15.))
def fmap(d, inj=None):
    k = GOOD[d['K']]; d = {a: b[k] for a, b in d.items()}; y, x, x0, A, v, K, th = (d[a].copy() for a in ('y', 'x', 'x0', 'A', 'v', 'K', 'th'))
    if inj is not None: f, r, p = inj; D = r * np.cos(th - p); g0 = np.random.default_rng(1); y = (1 - f) * y + f * A[:, None] * val(K, x - x0[:, None] - D[:, None])
    for it in range(5):
        u = x - x0[:, None]; w = 1 / (v + (.004 * A[:, None]) ** 2); X = np.stack([val(K, u), der(K, u), np.ones_like(u)], -1); X[..., 2] *= .01; Y = y / A[:, None]; W = w * A[:, None] ** 2; p = np.linalg.solve(np.einsum('nij,nik,ni->njk', X, X, W) + 1e-9 * np.eye(3), np.einsum('nij,ni,ni->nj', X, W, Y)[..., None])[..., 0]; x0 -= np.clip(np.nan_to_num(p[:, 1] / p[:, 0]), -20, 20); A *= np.clip(np.nan_to_num(p[:, 0], nan=1), .5, 1.5)
    u = x - x0[:, None]; Y = y / A[:, None]; W = A[:, None] ** 2 / (v + (.004 * A[:, None]) ** 2); L0, L1 = val(K, u), der(K, u); X = np.stack([L0, L1, np.ones_like(u) * .01], -1); Ni = np.linalg.inv(np.einsum('nij,nik,ni->njk', X, X, W) + 1e-9 * np.eye(3)); pj = lambda q: q - np.einsum('nij,nj->ni', X, np.einsum('njk,nk->nj', Ni, np.einsum('nij,ni,ni->nj', X, W, q))); r = pj(Y); c = np.sqrt((r ** 2 * W).mean(1)); ok = c < 3 * np.median(c); F = np.zeros((len(RHO), len(PA))); E = F.copy()
    for i, R_ in enumerate(RHO):
        for j, P_ in enumerate(PA):
            q = pj(val(K, u - (R_ * np.cos(th - P_))[:, None]) - L0); a = (q * r * W).sum(1)[ok]; b = (q * q * W).sum(1)[ok]; s = a.sum() / b.sum(); t = d['tid'][ok]; _, g = np.unique(t, return_inverse=True); a_, b_ = np.bincount(g, a), np.bincount(g, b); F[i, j] = s; E[i, j] = np.sqrt(((a_ - s * b_) ** 2).sum()) / b.sum()
    return F, E, np.median(A)
def job(s): 
    try: d = load(s); return fmap(d) if len(d['t']) > 200 else None
    except Exception: return None
if __name__ == '__main__':
    out = open('programs/planets/out/hwfourth.txt', 'w')
    def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
    d = load(S); F, E, A = fmap(d); say('target flux', A, 'windows', len(d['t']), 'transits', len(np.unique(d['tid'])), 'gates', np.unique(d['g']))
    fl = {s: np.nanmedian(np.nansum(np.where(np.isfinite(m[:, 11:]), m[:, 11:] - m[:, 9:10], np.nan), 1)) for s in REF for m in [np.load(f"{W}/{s}.npz")["m"]]}; ft = fl.get(S, np.nansum(np.load(f"{W}/{S}.npz")["m"][:, 11:] - np.load(f"{W}/{S}.npz")["m"][:, 9:10], 1)); ft = np.median(ft); rf = sorted(fl, key=lambda s: abs(np.log(fl[s] / ft)))[:150]
    with Pool(3) as p: R_ = [r for r in p.imap_unordered(job, rf, chunksize=2) if r is not None]
    RF = np.array([r[0] for r in R_]); say(len(R_), 'reference stars, flux', np.percentile([r[2] for r in R_], [10, 50, 90]).round()); md = np.median(RF, 0); sc = 1.4826 * np.median(abs(RF - md), 0); s16 = (np.quantile(RF, .975, 0) - np.quantile(RF, .025, 0)) / 3.92; sc = np.maximum(sc, s16); np.savez('data/planets/hwd/fourth.npz', F=F, E=E, md=md, sc=sc, RHO=RHO, PA=PA, RF=RF)
    lim = lambda F_, E_: (F_ - md) + 1.96 * np.hypot(sc, E_); e_ = np.hypot(sc, E)
    say('rho mas | au | f best over PA | its error | largest 95% upper limit over PA | median error | references: max over PA 95% quantile')
    for i, R0 in enumerate(RHO): z = (F[i] - md[i]); j = (z / e_[i]).argmax(); say('%4d %6.1f  %7.3f +- %.3f at PA %3d   upper %.3f   err %.4f   ref %.3f' % (R0, R0 / 6.062, z[j], e_[i, j], np.degrees(PA[j]), lim(F, E)[i].max(), np.median(e_[i]), np.quantile((RF[:, i] - md[i]).max(1), .95)))
    say('significance map (f - reference median)/error, largest over the map: %.1f; references largest: %s' % (((F - md) / e_).max(), np.percentile([((r[0] - md) / np.hypot(sc, r[1])).max() for r in R_], [50, 90, 95, 99]).round(1)))
    say('smallest significance at which a star with f = 0.07 (0.05) is excluded over PA:'); say({int(R0): ((.07 - (F[i] - md[i])) / e_[i]).min().round(1).item() for i, R0 in enumerate(RHO)}, {int(R0): ((.05 - (F[i] - md[i])) / e_[i]).min().round(1).item() for i, R0 in enumerate(RHO)})
    say('injection of f = 0.07 in the same windows: recovered f (mean over 6 PA) and lowest significance')
    for i, R0 in enumerate(RHO): 
        q = [fmap(d, (.07, R0, PA[j]))[0:2] for j in range(0, 24, 4)]; f = [a[0][i, j] - md[i, j] for a, j in zip(q, range(0, 24, 4))]; s = [(a[0][i, j] - md[i, j]) / np.hypot(sc[i, j], a[1][i, j]) for a, j in zip(q, range(0, 24, 4))]; say(int(R0), 'f %.3f' % np.mean(f), 'significance', np.min(s).round(1), 'to', np.max(s).round(1))
