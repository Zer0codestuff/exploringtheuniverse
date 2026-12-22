"""Lower mass limits of the passes of the second search from Gaia alone: pass2_mass.py [jc] -> data/lensing/pass2_mass[_jc].parquet. One process, resumable.
Real passes, and mirror passes with the reflected light curve as the control. Visit-merged positions + G, errors of each scaled so that the best lens has reduced chi2 = 1. For fixed M the parallax is theta_E / (8.144 M), theta_E solved with it.
loss_M: chi2 loss of a lens of mass M (one-sided: 0 if the best fit is lighter ... then 'best' says so), without and with unrelated light in G (fs free, suffix b). low4: mass where the loss reaches 4 (about 97.5%)."""
import os; os.environ["OMP_NUM_THREADS"] = "1"
import sys, glob, time, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
from scipy.optimize import least_squares; import ground_auto as GA; from rank_low import u
MS = (30., 10., 5., 3., 2.3, 2., 1.7, 1.4, 1.2, 1., .7, .5, .3, .2, .1, .05)
def one(s, kind):
    a, g, h, ra, de = GA.export(int(s)); p = "p" if kind == "real" else "m"; t, S, C, w, e, E, N = a.t.values, np.sin(a.scan_angle.values), np.cos(a.scan_angle.values), a.w.values, a.sigma.values, a.pE.values, a.pN.values; X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]); y = 1e3 * g.mag.values; y = y if kind == "real" else 2 * np.median(y) - y; ey, tg, Eg, Ng = 1e3 * g.err.values, g.t.values, g.pE.values, g.pN.values; Q0 = [h[p + "_t0"], h[p + "_tE"], abs(h[p + "_u0"]), h[p + "_piE"]]
    def lin(q): x, z = u(q, t, E, N); X = np.column_stack([X5, (S * x + C * z) / (x * x + z * z + 2)]) / e[:, None]; b = np.linalg.lstsq(X, w / e, rcond=None)[0]; return w / e - X @ b, b, X
    def lig(q, fs): x, z = u(q, tg, Eg, Ng); z = x * x + z * z; v = y + 2500 * np.log10(1 + fs * ((z + 2) / np.sqrt(z * (z + 4)) - 1)); return (v - np.average(v, weights=ey ** -2)) / ey
    full = lambda x, pi=None: np.r_[x[:3], (x[4] if pi is None else pi) * np.array([np.sin(x[3]), np.cos(x[3])])]
    def fit(x0s, pi=None, bl=False, loss="linear"):
        n = 4 + (pi is None); lo, hi = np.r_[-4, np.log(.004), -12, -20, [0] * (pi is None), [.1] * bl], np.r_[4, 1.8, 12, 20, [6] * (pi is None), [1.] * bl]; best = None
        def fun(x): q = full(x, pi); r, b, _ = lin(q); return np.r_[r + (0 if b[-1] > 0 else 4), lig(q, x[-1] if bl else 1.)]
        for x0 in x0s:
            try: r = least_squares(fun, np.clip(np.r_[np.r_[x0[:4], [x0[4]] * (pi is None)], [.9] * bl], lo + 1e-6, hi - 1e-6), bounds=(lo, hi), x_scale=np.r_[.02, .1, .1, .4, [.05] * (pi is None), [.1] * bl], loss=loss, max_nfev=80)
            except (np.linalg.LinAlgError, ValueError): continue
            if lin(full(r.x, pi))[1][-1] > 0 and (best is None or r.cost < best.cost): best = r
        return best
    st = [np.r_[Q0[0], np.log(k * Q0[1]), sg * Q0[2], a_, min(max(Q0[3], .05), 3)] for k in (1, 1.8) for sg in (1, -1) for a_ in np.arange(0, 6.2, .785)]; B = fit(st, loss="soft_l1"); v = lig(full(B.x), 1.); k = np.abs(v) < 5 * max(1, 1.4826 * np.median(np.abs(v))); y, ey, tg, Eg, Ng = y[k], ey[k], tg[k], Eg[k], Ng[k]; B = fit([B.x]); f1, f2 = ((lin(full(B.x))[0] ** 2).sum() / (len(t) - 6)) ** .5, ((lig(full(B.x), 1.) ** 2).sum() / (len(tg) - 6)) ** .5; e, ey = e * f1, ey * f2; B = fit([B.x] + st[::5]); r, b, X = lin(full(B.x)); th = b[-1]
    n0 = w / e - X5 / e[:, None] @ np.linalg.lstsq(X5 / e[:, None], w / e, rcond=None)[0]; o = np.argsort(tg); m = lig(full(B.x), 1.); T = tg / 3; P = np.stack([T ** i for i in range(6)], 1) / ey[:, None]; mm = np.interp(t, tg[o], (y * 0 + (m * ey - y))[o]); Xn = np.column_stack([X5, mm * S, mm * C]) / e[:, None]; nb = w / e - Xn @ np.linalg.lstsq(Xn, w / e, rcond=None)[0]
    out = dict(source_id=int(s), kind=kind, t0=2017.5 + B.x[0], tE=365.25 * np.exp(B.x[1]), u0=abs(B.x[2]), piE=B.x[4], thE=th, e_thE=np.linalg.inv(X.T @ X)[-1, -1] ** .5, best=th / 8.144 / max(B.x[4], 1e-4), f_pos=f1, f_G=f2, pos_alone=(n0 ** 2).sum(), pos_neigh=(nb ** 2).sum(), pos_lens=(r ** 2).sum(), G_quintic=((y / ey - P @ np.linalg.lstsq(P, y / ey, rcond=None)[0]) ** 2).sum(), G_lens=(m ** 2).sum(), G_const=(((y - np.average(y, weights=ey ** -2)) / ey) ** 2).sum(), visits=len(t))
    for bl in (False, True):
        x = B.x if not bl else None; B1 = B if not bl else fit([B.x] + st[::5], bl=True); L = []; last = B1.x[:5]
        for M in MS:
            tt = lin(full(B1.x[:5]))[1][-1]
            for _ in range(3): z = fit([last, B1.x[:5]] + (st[1::6] if M in (30., 1.4) else []), pi=tt / 8.144 / M, bl=bl); tt = lin(full(z.x, tt / 8.144 / M))[1][-1] if z is not None else tt
            if z is None: L.append(np.nan); continue
            last = np.r_[z.x[:4], .1]; L.append(2 * (z.cost - B1.cost))
        L = np.array(L) - min(0., np.nanmin(L)); j = int(np.nanargmin(L)); lm = np.log(MS); sfx = "b" if bl else ""; out["fit%s" % sfx] = MS[j]; out.update({"loss%g%s" % (M, sfx): (l if M < MS[j] else 0.) for M, l in zip(MS, L) if M in (2.3, 1.4, 1.)}); i = next((i for i in range(j, len(MS)) if L[i] >= 4), None); out["low4" + sfx] = np.nan if i is None else float(np.exp(np.interp(4, [L[i - 1], L[i]], [lm[i - 1], lm[i]]))) if i > 0 else MS[0]
    return out
if __name__ == "__main__":
    tag = "_jc" if "jc" in sys.argv else ""; F = f"data/lensing/pass2_mass{tag}.parquet"; O = pd.read_parquet(F).to_dict("records") if os.path.exists(F) else []; done = {(int(x["source_id"]), x["kind"]) for x in O}; J = [(int(4379409552792501376), "real")] if not tag else []
    for kind in ("real", "mirror"):
        d = pd.read_parquet(f"data/lensing/final2_{kind}{tag}.parquet"); J += [(int(s), kind) for s in d[d.ok].source_id if (int(s), kind) not in J]
    for s, kind in J:
        if (s, kind) in done: continue
        T = time.time()
        try: r = one(s, kind)
        except Exception as x: r = dict(source_id=s, kind=kind, error=repr(x)[:150])
        O.append(r); pd.DataFrame(O).to_parquet(F); print(s, kind, r.get("error") or "thE %.2f best %.2f loss1.4 %.1f (blend %.1f) loss2.3 %.1f low4 %.2f (%.2f) pos %.0f/%.0f/%.0f" % tuple(r[k] for k in ("thE", "best", "loss1.4", "loss1.4b", "loss2.3", "low4", "low4b", "pos_alone", "pos_neigh", "pos_lens")), "%.0f s" % (time.time() - T), flush=True)
