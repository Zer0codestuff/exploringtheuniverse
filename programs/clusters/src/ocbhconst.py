"""Round 6, repaired: one mean velocity per cluster, no linear field; same step in the simulations. ocbhconst.py"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfield as B, ocbhrun as U, ocbhcal as Cc, ocbhfit as E
def mean0(t):
    t = t.copy(); vb, vp, e, R = t.vb.values.copy(), t.vp.values.copy(), t.e.values, t.R.values
    for j in t.groupby("ID").indices.values():
        w = (R[j] < 2) / (e[j] ** 2 + .09)
        for v in (vb, vp):
            m = np.median(v[j][R[j] < 2])
            for _ in range(40): g = w / (1 + ((v[j] - m) / .4) ** 2); m = (g * v[j]).sum() / g.sum()
            v[j] -= m
    t["vb"], t["vp"] = vb, vp; return t
def data(): s = U.load(); s["vb"], s["vp"] = s.ub, s.up; return s
if __name__ == "__main__":
    s = data(); n = s.groupby("ID").ID.transform("size"); med = s.groupby("ID").size().median(); J = {}
    for nm, t, sf in (("few stars", s[n <= med].reset_index(drop=True), 6), ("many stars", s[n > med].reset_index(drop=True), 4), ("few stars, radial velocity known", s[(n <= med) & s.hasrv].reset_index(drop=True), 0), ("all", s, 5)):
        o, l = B.go(t); b, h = o[0][1], o[0][2].astype(float); q = np.exp(np.log(E.MQ) @ o[0][3]); print(nm, "clusters", t.ID.nunique(), "DATA f %.3f gain %.1f upper %.3f" % B.top(l), np.round(l - l[0], 1), flush=True); J[nm] = l.tolist(); sg = Cc.segs(t)["mass + 15 percent remnants"] if sf else None
        for f, g, k0 in ((0., None, sf), (0., sg, min(sf, 4)), (.02, None, min(sf, 3))):
            if k0: r = np.array([B.top(B.go(mean0(U.fake(t, f, b, h, q, 800 + k, seg=g)))[1]) for k in range(k0)]); J[f"{nm} f{f} {'seg' if g else 'plain'}"] = r.tolist(); print(f"  simulated f {f} {'observed mass profile + remnants' if g else 'Plummer'}: f {r[:, 0].round(3)} gain {r[:, 1].round(1)} upper {r[:, 2].mean():.3f}", flush=True)
    json.dump(J, open(U.O + "const.json", "w"))
