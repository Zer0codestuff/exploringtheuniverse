"""Calibration of epimg_fit on the reference stars: (a) strongest false companion in the untouched star, (b) recovery of injected companions like the one of HD 7977 (static and moving fits)."""
import os, sys, glob, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import epimg_fit as F; from concurrent.futures import ProcessPoolExecutor
z = np.load(F.LSF); C, sp = z["C"], z["sp"]; S = lambda x: np.interp(np.abs(x), np.arange(12) * 50 + 25., sp)


def one(sid):
    try:
        s = F.Star(sid, C, S); g, M = s.grid(st=50); r = np.hypot(*np.meshgrid(g, g)); M = np.where(r > 90, M, 0); j, i = np.unravel_index(M.argmax(), M.shape); q, cq, l0 = s.fit([g[i], g[j], 0, 0], False)
        rng = np.random.default_rng(sid % 2 ** 32); pa = rng.uniform(0, 2 * np.pi); v = rng.normal(0, 6, 2); f = .0145; X, Y = 231 * np.sin(pa), 231 * np.cos(pa)
        s = F.Star(sid, C, S, inj=(X, Y, *v, f)); p, cp, l = s.fit([X + rng.normal(0, 10), Y + rng.normal(0, 10), 0, 0], True); e = np.sqrt(np.diag(cp)); u = np.array([np.sin(pa), np.cos(pa)]); w = np.array([-u[1], u[0]])
        dx, dv = p[:2] - [X, Y], p[2:] - v; return dict(sid=sid, n=s.good.sum(), scale=s.scale, false_dchi2=l0[0], false_f=l0[1], false_sep=np.hypot(*q[:2]), dchi2=l[0], f=l[1], dr=dx @ u, dtan=dx @ w, dvr=dv @ u, dvt=dv @ w, ex=e[0], ey=e[1], evx=e[2], evy=e[3], dvx=dv[0], dvy=dv[1])
    except Exception as e: return dict(sid=sid, err=repr(e)[:80])


if __name__ == "__main__":
    ids = pd.read_csv(F.O + "/../epimg_refs.csv").source_id.tolist()[:int(sys.argv[1])]
    with ProcessPoolExecutor(4) as ex: d = pd.DataFrame(ex.map(one, ids))
    d.to_csv(F.O + "/../epimg_inj.csv", index=False); d = d[d.n > 200]; print(len(d), "stars"); print(d.describe(percentiles=[.05, .16, .5, .84, .95]).T.drop("sid").round(5).to_string())
    print("pulls: vx %.2f vy %.2f" % (np.std(d.dvx / d.evx), np.std(d.dvy / d.evy)))
