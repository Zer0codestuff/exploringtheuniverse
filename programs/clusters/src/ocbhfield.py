"""Round 6: the linear field fit of the data step put into the simulations, too. ocbhfield.py"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F, ocbhfit as E, ocbhrun as U
FG = np.array([0, .005, .01, .02, .04, .07, .11, .16, .25]); E.MQ = U.MQ = np.geomspace(.1, 40, 20)
def refit(t):
    """same robust linear field as in ocbhdata.py, from the stars outside 0.5 r50, subtracted from all"""
    t = t.copy(); x, y = (t.R * np.cos(t.th)).values * t.a.values, (t.R * np.sin(t.th)).values * t.a.values; vb, vp, e, R = t.vb.values.copy(), t.vp.values.copy(), t.e.values, t.R.values
    for j in t.groupby("ID").indices.values():
        A = np.c_[np.ones(len(j)), x[j], y[j]]; u = R[j] > .5; w = 1 / (e[j] ** 2 + .09)
        for v in (vb, vp):
            p = np.array([np.median(v[j][u]), 0, 0]); vj = v[j]
            for _ in range(40): g = w / (1 + ((vj - A @ p) / .4) ** 2) * u; p = np.linalg.solve((A * g[:, None]).T @ A + np.diag([1e-9, 40., 40.]), (A * g[:, None]).T @ vj)
            v[j] = vj - A @ p
    t["vb"], t["vp"] = vb, vp; return t
def go(t): o = U.fit(t, FG); return o, U.ln(o)
def top(l): j = l.argmax(); ff = np.linspace(0, FG[-1], 2501); li = np.interp(ff, FG, l); return FG[j], l[j] - l[0], ff[li > l.max() - 1.92].max()
if __name__ == "__main__":
    s = U.load(); n = s.groupby("ID").ID.transform("size"); med = s.groupby("ID").size().median()
    for nm, t in (("few stars", s[n <= med].reset_index(drop=True)), ("many stars", s[n > med].reset_index(drop=True))):
        o, l = go(t); b, h = o[0][1], o[0][2].astype(float); q = np.exp(np.log(E.MQ) @ o[0][3]); print(nm, "DATA f %.3f gain %.1f upper %.3f" % top(l), np.round(l - l[0], 1), flush=True)
        for f in (0., .04):
            for lab, G in (("no field fit", lambda x: x), ("with field fit", refit)): r = np.array([top(go(G(U.fake(t, f, b, h, q, 700 + k)))[1]) for k in range(5 if f == 0 else 3)]); print(f"  simulated f {f} {lab}: f {r[:, 0].round(3)} gain {r[:, 1].round(1)} upper {r[:, 2].mean():.3f}", flush=True)
