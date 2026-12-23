"""Round 6: every cluster with its own wide share per radial range (pulled to the common one with the weight of 5 stars). ocbhown.py"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfield as B, ocbhrun as U, ocbhcal as Cc, ocbhfit as E, ocbhconst as K
FG = np.array([0, .005, .01, .02, .03, .04, .07, .11]); PW = 5.
def fit(t, n=45):
    gi = U.gid(t); ng = gi.max() + 1; st = np.r_[0, np.flatnonzero(np.diff(gi)) + 1]; k = np.digitize(t.R, E.RB) - 1; c = gi * 7 + k; N = np.bincount(c, minlength=ng * 7); P = U.parts(t, FG); O = []; b = np.full(7, .3); B2 = np.full(ng * 7, .3, "f4"); h = np.full(4, .25, "f4")
    for Pi in P:
        l0 = -1e99
        for it in range(n):
            bs = B2[c]; J = Pi[:, :, 1:] * (bs[:, None] * h); S = Pi[:, :, 0] * (1 - bs); W = S + J.sum(2) + 1e-30; C = np.add.reduceat(np.log(W), st, axis=1); m = C.max(0); q = np.exp(C - m); lc = m + np.log(q.mean(0)); q /= q.sum(0); r = (J / W[:, :, None] * q[:, gi][:, :, None]).sum(0); pr = (PW * (b[np.arange(7)] * np.log(np.tile(B2, 1).reshape(ng, 7) + 1e-9) + (1 - b) * np.log(1 - B2.reshape(ng, 7) + 1e-9))).sum(); l = lc.sum() + pr
            if abs(l - l0) < .02 and it > 6: break
            l0 = l; R = np.bincount(c, r.sum(1), ng * 7); b = np.clip(np.bincount(np.tile(np.arange(7), ng), (R + PW * np.tile(b, ng)) / (N + PW) * (N + .01), 7) / (np.bincount(np.tile(np.arange(7), ng), N + .01, 7)), .01, .97); B2 = np.clip((R + PW * np.tile(b, ng)) / (N + PW), .005, .98).astype("f4"); h = (r.sum(0) / r.sum()).astype("f4")
        O.append((l, b.copy(), h.copy(), q, B2.copy()))
    return O
def fake(t, f, o, seed, seg):
    q = np.exp(np.log(E.MQ) @ o[3]); gi = U.gid(t); k = np.digitize(t.R, E.RB) - 1; bs = o[4][gi * 7 + k]; one = np.ones(7); n, w = U.fake(t, f, 0 * one, o[2].astype(float), q, seed, seg), U.fake(t, f, one, o[2].astype(float), q, seed, seg); u = np.random.default_rng(seed + 9).random(len(t)) < bs; n.loc[u, ["vb", "vp"]] = w.loc[u, ["vb", "vp"]]; return K.mean0(n)
if __name__ == "__main__":
    s = K.data(); n = s.groupby("ID").ID.transform("size"); med = s.groupby("ID").size().median()
    for nm, t in (("all", s), ("few stars", s[n <= med].reset_index(drop=True))):
        O = fit(t); l = np.array([o[0] for o in O]); print(nm, "DATA lnL over", FG, np.round(l - l[0], 1), flush=True); g = Cc.segs(t)["numbers"]
        for f in (0., .02, .04): r = np.array([(lambda x: x - x[0])(np.array([o[0] for o in fit(fake(t, f, O[0], 60 + k, g))])) for k in range(5)]); print(f"  simulated f {f}: lnL(.02) {r[:, 3].round(1)} lnL(.04) {r[:, 5].round(1)} lnL(.07) {r[:, 6].round(1)}", flush=True)
