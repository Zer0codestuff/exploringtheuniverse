"""Round 10: only the MEAN motion of each stream (mode of the density), needed for orbits and predictions; no spread is computed or printed."""
import sys, json, numpy as np; sys.path.insert(0, "programs/clusters/src"); import ststream as S
W = {"Indus": (-120, 20), "Jhelum": (0, 0), "ATLAS": (-130, 20), "Aliqa": (-120, 20), "Phoenix": (45, 15), "C-19": (0, 0)}; out = {}
for n in W:
    t = S.table(n); R = S.rot(n); f1, f2, m1, m2, e1, e2, c = S.motion(t, R); sx = S.sun(f1, f2, R); vg = t.V.values + sx[2]
    if n == "C-19": k = t.prob.values > .5; print("frame check: phi1 off by %.4f deg" % np.abs(f1 - t.p1).max(), "| gradient of V_gsr:", np.round(np.polyfit(f1[k] / 10, vg[k], 2), 1)); V = np.median(vg[k & (np.abs(f1 - 10) < 12)]); d = 18.; f0 = 10.; k &= np.abs(f1 - 10) < 12
    else:
        k = (t.feh.values < -1.5) & (e1 < .06); f0 = 0.
        g = np.arange(-250, 250, 4.); 
        if n == "Jhelum":                                                       # broad stream: strongest peak in motions first
            pass
        else: k &= np.abs(vg - W[n][0]) < W[n][1]
        d = 10**(S.DM[n][0] / 5 - 2)
    k &= (np.abs(S.K * d * m2 + sx[1]) < 60) & (np.abs(S.K * d * m1 + sx[0]) > 80)      # a stream moves along itself
    X = np.c_[m1[k], m2[k]]; D = np.exp(-.5 * ((X[:, None] - X[None])**2).sum(2) / .25**2).sum(1); i = np.argmax(D); w = np.hypot(*(X - X[i]).T) < .5; m = np.median(X[w], 0); 
    if n != "C-19": V = float(np.median(vg[k][w])) if n != "Jhelum" else None
    if n == "Jhelum": q = vg[k][w]; h = np.array([(np.abs(q - x) < 15).sum() for x in g]); V = float(g[np.argmax(h)]); print("Jhelum V counts within 15 km/s of", V, h.max(), "median of others", np.median(h))
    al, ac = S.K * d * m[0] + float(np.squeeze(S.sun(np.array([f0]), np.array([0.]), R)[0])), S.K * d * m[1] + float(np.squeeze(S.sun(np.array([f0]), np.array([0.]), R)[1])); out[n] = dict(phi1=f0, d=d, m1=m[0], m2=m[1], al=al, ac=ac, vg=V); print("%-8s stars near the mode %3d of %3d | mean motion along %.2f across %.2f mas/yr -> without the Sun: along %.0f across %.0f sight %.0f km/s, kpc %.1f" % (n, w.sum(), k.sum(), *m, al, ac, V, d))
json.dump(out, open(S.O + "mean.json", "w"))
