"""Round 6: the stack fit. Share of binaries free in each radial range (common to all clusters), four free widths, dynamical mass of each cluster marginalised. EM. ocbhfit.py test"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F, ocbhfore2 as T
FG, MQ = T.FG, T.MQ; RB = np.array([0, .12, .25, .45, .8, 1.4, 2.5, 1e9])
def em(Pi, k, st, gi, b, h, n=60, tol=.02):
    """Pi: mass grid x star x (1 + widths); k radial range of each star"""
    nk = len(RB) - 1; l0 = -1e99; cnt = np.bincount(k, minlength=nk).astype(float)
    for it in range(n):
        S = Pi[:, :, 0] * (1 - b[k]); J = Pi[:, :, 1:] * (b[k][:, None] * h); W = S + J.sum(2) + 1e-30; C = np.add.reduceat(np.log(W), st, axis=1); m = C.max(0); q = np.exp(C - m); l = (m + np.log(q.mean(0))).sum(); q /= q.sum(0)
        if l - l0 < tol and it > 5: break
        l0 = l; r = (J / W[:, :, None] * q[:, gi][:, :, None]).sum(0); b = np.clip((np.bincount(k, r.sum(1), nk) + .2) / (cnt + 1), .001, .98).astype("f4"); h = (r.sum(0) + .1) / (r.sum() + .4); h = h.astype("f4")
    return l, b, h, q
def scan(P, w, gi, full=False):
    st = np.r_[0, np.flatnonzero(np.diff(gi)) + 1]; k = np.digitize(w, RB) - 1; b = np.full(len(RB) - 1, .25, "f4"); h = np.full(P.shape[3] - 1, .25, "f4"); O = []
    for Pi in P: l, b, h, q = em(Pi, k, st, gi, b, h); O.append((l, b.copy(), h.copy(), q))
    return O if full else np.array([o[0] for o in O])
def best(l):
    j = l.argmax(); f = FG[j]
    if 0 < j < len(FG) - 1: c = np.polyfit(FG[j - 1:j + 2], l[j - 1:j + 2], 2); f = -c[1] / 2 / c[0]
    u = FG[l > l.max() - 1.92]; ff = np.linspace(0, FG[-1], 1101); li = np.interp(ff, FG, l); up = ff[li > l.max() - 1.92].max(); return f, l[j] - l[0], up
if __name__ == "__main__":
    c, m = F.sample(); s = F.setup(c, m); s = s[(s.e < .1) & (s.groupby("ID").G.transform("size") > 60)].sort_values("ID", kind="stable").reset_index(drop=True); gi = s.groupby("ID").ngroup().values; print("stars", len(s), "clusters", gi.max() + 1, "by radial range at f = 0 (Plummer)", flush=True)
    for f, bn, seg in ((0, .2, .8), (0, .35, .5), (0, .5, .6), (.01, .35, .5), (.02, .35, .5), (.04, .35, .5), (.02, .2, .8)):
        o = []
        for j in range(4): w, v = F.fake(s, f, bn, seg, np.random.default_rng(100 * j + int(1000 * f) + int(10 * bn))); o.append(best(scan(T.parts(s, w, v), w, gi)))
        o = np.array(o); print(f"true f {f:.3f} binaries {bn} size {seg}: best f {o[:, 0].mean():.4f} +- {o[:, 0].std():.4f}, gain {np.round(o[:, 1], 1)}, upper limit {o[:, 2].mean():.3f}", flush=True)
