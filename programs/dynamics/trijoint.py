"""Side job: positions and velocities together, two Kepler orbits. Velocity factor of each orbit: fixed at 1 (both companions dark) or free. trijoint.py id [id ...] | all"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import cdnraw, gamsrv as V, joint; from tritest import cols, T; from gdr4 import fit; from scipy.optimize import least_squares; O = V.O
R = pd.read_parquet(T + "rv.parquet"); Q = pd.read_parquet(T + "test.parquet").set_index("source_id")
def run(i, free, ov=None, inner=True):
    r = Q.loc[i]; b = cdnraw.load(i); t, th, w = b.t.values, b.th.values, b.w.values; sg = np.hypot(b.s.values, .03); s, c = np.sin(th), np.cos(th); X = fit.design(b, 1); tv, v, ev = joint.rvget(R[R.source_id == i]); m = np.median(v); g = np.abs(v - m) < 60; tv, v, ev = tv[g], v[g], np.hypot(ev[g], .3); best = None
    for eo in ([r.eo, .1, .5] if ov is None else [ov]):
        for ei in ([r.ei, .1, .3, .6] if inner else [0.]):
            for fo in np.arange(3) / 3 * 2 * np.pi:
                # phases by a grid, sign combinations by the linear fit
                z = None
                for fi in (np.arange(8) / 8 * 2 * np.pi if inner else [0.]):
                    for fo2 in fo + np.arange(3) / 9 * 2 * np.pi:
                        D = np.hstack([X, cols(t, s, c, r.Po, eo, fo2)] + ([cols(t, s, c, r.Pi, ei, fi)] if inner else [])) / sg[:, None]; p = np.linalg.lstsq(D, w / sg, rcond=1e-9)[0]; x2 = np.minimum((w / sg - D @ p)**2, 50).sum()
                        if z is None or x2 < z[0]: z = (x2, fo2, fi, p)
                if best is None or len(best) < 6 or z[0] < best[-1][0]: best = sorted((best or []) + [(z[0], eo, ei, z[1], z[2], z[3])], key=lambda y: y[0])[:6]
    B = None
    def parts(x): 
        y = X @ x[:5] + cols(t, s, c, np.exp(x[5]), x[6], x[7]) @ x[8:12]; vo = V.vz(np.exp(x[5]), x[6], x[7], x[8:12], x[2], tv); vi = 0
        if inner: y = y + cols(t, s, c, np.exp(x[15]), x[16], x[17]) @ x[18:22]; vi = V.vz(np.exp(x[15]), x[16], x[17], x[18:22], x[2], tv)
        return y, vo, vi
    for _, eo, ei, fo, fi, p in best:
        for so in (1, -1):
            for si in ((1, -1) if inner else (1,)):
                x0 = np.r_[p[:5], np.log(r.Po), min(eo, .9), fo, p[5:9], m, so, si, (np.r_[np.log(r.Pi), min(ei, .9), fi, p[9:13]] if inner else [])]; lo = np.full(len(x0), -np.inf); hi = -lo; lo[2] = .05; lo[6], hi[6] = 0, .95; lo[5], hi[5] = np.log(r.Po) - .5, np.log(r.Po) + 1.2
                if inner: lo[16], hi[16] = 0, .95; lo[15], hi[15] = np.log(r.Pi) - .1, np.log(r.Pi) + .1
                for k, q in ((13, so), (14, si)): lo[k], hi[k] = (q * 1 - (1e-6 if not free else (.95 if q > 0 else 4)), q * 1 + (1e-6 if not free else (4 if q > 0 else .95)))
                f = lambda x: (lambda a: np.r_[(w - a[0]) / sg, (v - x[12] - x[13] * a[1] - x[14] * a[2]) / ev])(parts(x)); x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
                try: q = least_squares(f, x0, bounds=(lo, hi), x_scale=np.r_[np.full(5, .1), .02, .05, .1, np.full(4, .1), .5, .05, .05, ([.005, .05, .1] + [.05] * 4 if inner else [])], loss="soft_l1", f_scale=3, max_nfev=60)
                except Exception: continue
                if B is None or q.cost < B.cost: B = q
    x = B.x; a = parts(x); ra, rv = (w - a[0]) / sg, (v - x[12] - x[13] * a[1] - x[14] * a[2]) / ev; ch = max(2 * B.cost / (len(ra) + len(rv) - len(x)), 1); C = np.linalg.pinv(B.jac.T @ B.jac) * ch; e = np.sqrt(np.diag(C)); A = lambda y, P: O.semi(y) / x[2] / np.exp(P)**(2 / 3); g = np.random.default_rng(1).multivariate_normal(x, C, 300, check_valid="ignore"); S = lambda j, k: np.std([O.semi(y[j:j + 4]) / y[2] / np.exp(y[k])**(2 / 3) for y in g]); o = dict(source_id=i, cost=2 * B.cost, plx=x[2], eplx=e[2], Po=np.exp(x[5]), ePo=e[5], eo=x[6], eeo=e[6], Ao=A(x[8:12], x[5]), eAo=S(8, 5), so=abs(x[13]), eso=e[13], x2a=np.mean(np.minimum(ra**2, 25)), x2v=np.mean(np.minimum(rv**2, 25)), na=len(ra), nv=len(rv), Ko=np.ptp(a[1]) / 2)
    if inner: o.update(Pi=np.exp(x[15]), ei=x[16], eei=e[16], Ai=A(x[18:22], x[15]), eAi=S(18, 15), si=abs(x[14]), esi=e[14], Ki=np.ptp(a[2]) / 2)
    return o
if __name__ == "__main__":
    pd.set_option("display.width", 250); r = []
    if sys.argv[1] == "all":
        from multiprocessing import Pool
        def safe(i):
            try: return run(i, True)
            except Exception as e: return dict(source_id=i, err=repr(e)[:80])
        L = [int(i) for i in Q.index[(Q.plx > 0) & (Q.nrv > 8)]]
        with Pool(3) as p: pd.DataFrame(p.map(safe, L, chunksize=4)).to_parquet(T + "joint.parquet")
        print("done", len(L)); sys.exit()
    for i in map(int, sys.argv[1:]):
        for k in (dict(free=True), dict(free=False), dict(free=False, inner=False)): o = run(i, **k); r.append(o); print({a: round(float(b), 3) if a != "source_id" else b for a, b in o.items()}, flush=True)
