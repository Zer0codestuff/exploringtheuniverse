"""Second stage for stars with a significant orbit: free parallax, scan-angle harmonics, half splits, lowest A allowed by the data."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import fitlib as F, bhscan as B
FR = B.FR; ES = np.array([0, .2, .4, .6, .75, .87])
def vet(g, D, P0):
    t, th, fw, y, se = B.prep(g); w = 1 / se ** 2; plx = 1 / D + B.ZP; o = {}
    # clip around the best orbit found by the first stage model
    X, yy, ww = F.xbase(t, th, fw, y, w, plx, B.EPLX); k = np.ones(len(t), bool)
    for _ in range(5):
        c0, C, a = F.pgramX(*F.xbase(t[k], th[k], fw[k], y[k], w[k], plx, B.EPLX), t[k], th[k], FR); z = F.kfit(t[k], th[k], fw[k], y[k], w[k], plx, B.EPLX, [1 / FR[np.argmin(C)]])
        chi, p, a_ = F.kchi(t, th, fw, y, w * 1.0, z["P"], z["e"], z["ph"], -1, -1); X0 = F.base(t, th, fw, 1); E = np.array([F.ecc_E(2 * np.pi * (u / z["P"] - z["ph"]), z["e"]) for u in t]); q = z["p"]
        r = (y - X0 @ q[:5] - (np.cos(E) - z["e"]) * (q[5] * np.cos(th) + q[6] * np.sin(th)) - np.sqrt(1 - z["e"] ** 2) * np.sin(E) * (q[7] * np.cos(th) + q[8] * np.sin(th))) / se
        sc = max(1.4826 * np.median(np.abs(r)), 1); k2 = np.abs(r) < 4.5 * sc
        if (k2 == k).all(): break
        k = k2
    a = (t[k], th[k], fw[k], y[k], w[k]); n = k.sum(); s2 = max(z["chi2"] / (n - 12), 1); o.update(n=n, nout=len(t) - n, s2=s2, P=z["P"], e=z["e"], a=z["a"], A=z["a"] * D / z["P"] ** (2 / 3))
    for nm, h, pr in (("free", (), 0), ("h2", (2,), 1), ("h23", (2, 3), 1), ("h123", (2, 3, 4), 1)):
        Xb = F.xbase(*a, *((plx, B.EPLX) if pr else (None, None)), h); c0, C, am = F.pgramX(*Xb, t[k], th[k], FR); i = np.argmin(C); o[f"S_{nm}"] = (n - 11 - 2 * len(h)) * np.log(c0 / C[i]); o[f"P_{nm}"] = 1 / FR[i]
        if nm == "free": o["plx_free"] = F.lin(*a, 1, 0, -1)[1][2]; o["S_free0"] = (n - 5) * np.log(F.lin(*a, 1, plx, B.EPLX)[0] / F.lin(*a, 1, 0, -1)[0])
    if o['S_h23'] < 35 and o['S_h2'] < 35: return o
    X = F.xbase(*a, plx, B.EPLX); Ps = np.exp(np.linspace(np.log(.05), np.log(60), 160)); C, am = F.kgridX(*X, t[k], th[k], Ps, ES, 24); C = C / s2; A = am * D / Ps[:, None, None] ** (2 / 3); m = min(C.min(), z["chi2"] / s2); q = C < m + 9
    o["Amin9"] = min(A[q].min(), o["A"]) if q.any() else o["A"]; o["Amax9"] = A[q].max() if q.any() else o["A"]; q = C < m + 25; o["Amin25"] = min(A[q].min(), o["A"]) if q.any() else o["A"]; return o
