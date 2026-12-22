"""Rank lens events by the LOWER limit on the mass. rank_low.py nproc out.csv --file ids.txt | id ...
Gaia only: positions + G of data/lensing/auto/<id>/ (written by ground_auto.export when missing). Errors of both scaled to reduced chi2 = 1 at the best lens. Dynesty, flat prior on the LENGTH of the parallax vector, blend off and on (light share fs 0.2 to 1 in G, unrelated to the lens).
Columns: m025 m16 m50 m84 (one-lens-no-blend), b025 (free blend), thE, e_thE, loss14 loss23 (chi2 loss of a 1.4 and 2.3 Msun lens from the profile), chi2 of star alone / brightening neighbour / lens, chi2 of G for quintic and lens, visits within 1 tE, fraction of the event covered."""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
from scipy.optimize import least_squares
def u(q, t, E, N): x = (t - q[0]) / np.exp(q[1]); p = np.hypot(q[3], q[4]) + 1e-12; h = np.arctan2(q[3], q[4]); S, C = np.sin(h), np.cos(h); return x * S + q[2] * C - p * E, x * C - q[2] * S - p * N
def job(s):
    try: return one(s)
    except Exception as e: return dict(source_id=int(s), error=repr(e)[:120])
def one(s):
    import dynesty; o = f"data/lensing/auto/{s}"
    if not os.path.exists(o + "/gaia_g.csv"): import ground_auto; ground_auto.export(int(s))
    a, g = pd.read_csv(o + "/astrometry.csv"), pd.read_csv(o + "/gaia_g.csv"); t, S, C, w, e, E, N = a.t.values, np.sin(a.scan_angle.values), np.cos(a.scan_angle.values), a.w.values, a.sigma.values, a.pE.values, a.pN.values; X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]); y, ey, tg, Eg, Ng = 1e3 * g.mag.values, 1e3 * g.err.values, g.t.values, g.pE.values, g.pN.values
    def mag(q, fs=1.): x, z = u(q, tg, Eg, Ng); z = x * x + z * z; return 2500 * np.log10(1 + fs * ((z + 2) / np.sqrt(z * (z + 4)) - 1))
    def lin(q=None, extra=None): 
        X = X5
        if q is not None: x, z = u(q, t, E, N); X = np.column_stack([X5, (S * x + C * z) / (x * x + z * z + 2)])
        if extra is not None: X = np.column_stack([X5, *extra])
        X = X / e[:, None]; b = np.linalg.lstsq(X, w / e, rcond=None)[0]; return w / e - X @ b, b, X
    def lig(q, fs=1.): v = y + mag(q, fs); return (v - np.average(v, weights=ey ** -2)) / ey
    fun = lambda q: np.r_[lin(q)[0] if lin(q)[1][-1] > 0 else lin()[0], lig(q)]; import ground_auto; h = ground_auto.row(s); best = None
    for tE in (h.p_tE, 2 * h.p_tE):
        for sg in (1, -1):
            for a_ in np.arange(0, 6.2, .785):
                try: r = least_squares(fun, [h.p_t0, np.log(tE), sg * abs(h.p_u0), max(h.p_piE, .05) * np.sin(a_), max(h.p_piE, .05) * np.cos(a_)], x_scale=[.02, .1, .1, .1, .1], loss="soft_l1", bounds=([-4, np.log(.005), -9, -4, -4], [4, 1.6, 9, 4, 4]), max_nfev=80)
                except (np.linalg.LinAlgError, ValueError): continue
                if lin(r.x)[1][-1] > 0 and (best is None or r.cost < best.cost): best = r
    q = best.x; v = lig(q); k = np.abs(v) < 5 * max(1, 1.4826 * np.median(np.abs(v))); y, ey, tg, Eg, Ng = y[k], ey[k], tg[k], Eg[k], Ng[k]; q = least_squares(fun, q, x_scale=[.02, .1, .1, .1, .1], max_nfev=200).x; c1, c2 = (lin(q)[0] ** 2).sum() / (len(t) - 6), (lig(q) ** 2).sum() / (len(tg) - 6); e = e * c1 ** .5; ey = ey * c2 ** .5; n_ = lin()[0]; mm = np.interp(t, np.sort(tg), mag(q)[np.argsort(tg)]); nb = lin(extra=(mm * S, mm * C))[0]; T = tg / 3; P = np.stack([T ** i for i in range(6)], 1) / ey[:, None]; qu = ((y / ey - P @ np.linalg.lstsq(P, y / ey, rcond=None)[0]) ** 2).sum(); r, b, X = lin(q); out = dict(source_id=int(s), t0=2017.5 + q[0], tE=np.exp(q[1]) * 365.25, u0=abs(q[2]), piE=np.hypot(q[3], q[4]), thE=b[-1], e_thE=np.linalg.inv(X.T @ X)[-1, -1] ** .5, err_scale=c1 ** .5, err_scale_G=c2 ** .5, pos_alone=(n_ ** 2).sum(), pos_neighbour=(nb ** 2).sum(), pos_lens=(r ** 2).sum(), G_const=(((y - np.average(y, weights=ey ** -2)) / ey) ** 2).sum(), G_quintic=qu, G_lens=(lig(q) ** 2).sum(), visits=len(t), near=int((np.abs(t - q[0]) < np.exp(q[1])).sum()), peak=mag(q).max())
    for bl in (0, 1):
        lo, hi = np.r_[q[0] - .3, q[1] - 1, -6, -3, -3, [.2] * bl], np.r_[q[0] + .3, q[1] + 1, 6, 3, 3, [1.] * bl]
        def ll(x): fs = x[5] if bl else 1.; r, b, X = lin(x[:5]); iv = np.linalg.inv(X.T @ X)[-1, -1]; return -.5 * ((r ** 2).sum() + (lig(x[:5], fs) ** 2).sum()) + .5 * np.log(iv) - (0 if b[-1] > 0 else 50) - np.log(np.hypot(x[3], x[4]) + 1e-4), np.array([b[-1], iv ** .5])
        n = dynesty.NestedSampler(ll, lambda v: lo + v * (hi - lo), len(lo), nlive=300, sample="rwalk", walks=25, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.3, print_progress=False); Z = n.results; p = np.exp(Z.logwt - Z.logz[-1]); G = np.random.default_rng(2); i = G.choice(len(p), 20000, p=p / p.sum()); th = np.abs(Z.blob[i, 0] + Z.blob[i, 1] * G.normal(size=len(i))); pi = np.hypot(Z.samples[i, 3], Z.samples[i, 4]); M = th / 8.144 / pi; Q = np.quantile(M, [.025, .16, .5, .84]); out.update(dict(zip(["b025", "b16", "b50", "b84"] if bl else ["m025", "m16", "m50", "m84"], Q))); out["lnZ_%d" % bl] = Z.logz[-1]; out["P14_%d" % bl] = (M > 1.4).mean(); out["P23_%d" % bl] = (M > 2.3).mean()
    return out
if __name__ == "__main__":
    ids = open(sys.argv[4]).read().split() if sys.argv[3] == "--file" else sys.argv[3:]; O = []
    with mp.get_context("spawn").Pool(int(sys.argv[1])) as p:
        for r in p.imap_unordered(job, ids): O.append(r); pd.DataFrame(O).to_csv(sys.argv[2], index=False); print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items() if k in ("source_id", "error", "m025", "m50", "b025", "thE", "piE", "pos_alone", "pos_neighbour", "pos_lens")}, flush=True)
