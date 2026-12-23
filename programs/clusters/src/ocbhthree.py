"""Round 6: small clusters against f = 0.04, 0.07; the three clusters with claimed cusps, own simulations. ocbhthree.py"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F, ocbhfield as B, ocbhrun as U, ocbhcal as Cc, ocbhfit as E, ocbhconst as K
s = K.data(); c = pd.read_parquet(U.O + "clu.parquet").set_index("ID"); n = s.groupby("ID").ID.transform("size"); med = s.groupby("ID").size().median(); o, l = B.go(s); b, h = o[0][1], o[0][2].astype(float); fg = np.array([0, .003, .006, .01, .015, .02, .03, .04, .06, .09]); nq = 60; E.MQ = U.MQ = np.geomspace(.3, 8, nq); J = {}
def one(t, bb): 
    kk = np.digitize(t.R, E.RB) - 1; P = U.parts(t, fg); W = P[..., 0] * (1 - bb[kk]) + (P[..., 1:] @ h.astype("f4")) * bb[kk]; C = np.log(W + 1e-30).sum(2); m = C.max(1); L = m + np.log(np.exp(C - m[:, None]).mean(1)); return L - L[0], U.MQ[C[0].argmax()]
for nm in ("NGC_3532", "NGC_2516", "NGC_6475"):
    t = s[s.ID == c.index[c.name == nm][0]].reset_index(drop=True); kk = np.digitize(t.R, E.RB) - 1; bb = b.copy()
    for _ in range(25): P = U.parts(t, np.array([0.]))[0] if _ == 0 else P; W0 = P[..., 0] * (1 - bb[kk]); W1 = (P[..., 1:] @ h.astype("f4")) * bb[kk]; C = np.log(W0 + W1).sum(1); w = np.exp(C - C.max()); w /= w.sum(); r = (w[:, None] * W1 / (W0 + W1)).sum(0); bb = np.clip((np.bincount(kk, r, 7) + 3 * b) / (np.bincount(kk, minlength=7) + 3), .01, .97).astype("f4")
    L, q = one(t, bb); print(nm, "stars", len(t), "wide share", bb.round(2), "mass factor", round(q, 2), "lnL over f", dict(zip(fg, L.round(1))), "f x mass:", (fg * q * t.M[0]).round(0), flush=True)
    sg = Cc.segs(t); 
    for lab in ("numbers", "mass + 15 percent remnants"): G = np.array([one(K.mean0(U.fake(t, 0., bb, h, np.array([q]), 100 + k, seg=sg[lab])), bb)[0].max() for k in range(40)]); print(f"   simulated f 0, {lab}: gain 50/90/max {np.percentile(G, [50, 90, 100]).round(1)}, share at or above the data {(G >= L.max()).mean():.3f}", flush=True)
    for lo, hi in ((0, .12), (.12, .25), (.25, .45), (.45, .8), (.8, 1.4)):
        k = t.R.between(lo, hi) & (np.hypot(t.vb, t.vp) < 3); v = np.r_[t.vb[k], t.vp[k]]; print(f"     R {lo}-{hi}: n {k.sum()} speed scale (1.483 MAD) {1.4826*np.median(abs(v)):.3f} +- {1.4826*np.median(abs(v))*1.17/len(v)**.5:.3f} km/s, error {t.e[k].median():.3f}")
E.MQ = U.MQ = np.geomspace(.1, 40, 20); t = s[n <= med].reset_index(drop=True); o, l = B.go(t); b, h = o[0][1], o[0][2].astype(float); q = np.exp(np.log(E.MQ) @ o[0][3]); g = Cc.segs(t)["numbers"]
for f in (.04, .07): r = np.array([(lambda x: (x[4] - x[0], x[5] - x[0]))(B.go(K.mean0(U.fake(t, f, b, h, q, 6000 + k, seg=g)))[1]) for k in range(8)]); print(f"small clusters, true f {f}: lnL(.04) - lnL(0) {np.sort(r[:, 0]).round(1)} (data {l[4]-l[0]:.1f}); lnL(.07) - lnL(0) {np.sort(r[:, 1]).round(1)} (data {l[5]-l[0]:.1f})", flush=True)
