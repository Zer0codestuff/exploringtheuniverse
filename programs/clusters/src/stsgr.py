"""Round 10: warm control: body of the Sagittarius dwarf galaxy in the S5 fields, same fit as the streams."""
import sys; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import ststream as S, numpy as np, json
S.END["Sgr"] = ((286., -30.5), (303., -31.5)); S.DM["Sgr"] = (17.116, 0.); import stfit as F
F.FAC["Sgr"] = (1.07, 1.07); F.FE0["Sgr"] = -1.4; t = S.table("Sgr"); f1, f2, m1, m2, e1, e2, c = S.motion(t, S.rot("Sgr")); sx = S.sun(f1, f2, S.rot("Sgr")); k = np.abs(t.V.values - 140) < 25
X = np.c_[m1[k], m2[k]]; D = np.exp(-.5 * ((X[:, None] - X[None])**2).sum(2) / .25**2).sum(1); m = np.median(X[np.hypot(*(X - X[np.argmax(D)]).T) < .5], 0); d = 26.5; F.ME["Sgr"] = dict(phi1=0., d=d, m1=m[0], m2=m[1], al=S.K * d * m[0] + sx[0].mean(), ac=S.K * d * m[1] + sx[1].mean(), vg=float(np.median((t.V.values + sx[2])[k]))); print({a: round(float(b), 1) for a, b in F.ME["Sgr"].items()}, "near its speed", k.sum(), "of", len(t))
DD = F.data("Sgr"); X, p = F.fit(DD, "Sgr", 24000); r = F.result(X, DD, p); print("stars used", len(DD["x"]), "errors", *(round(float(np.median(DD[q])), 1) for q in ("eV", "ea", "eb"))); print(json.dumps(r))
"""after opening: the galaxy is 10 degrees wide, so its mean motion (170 km/s in sight) shows differently at each place (perspective): add phi2 to the track"""
i = {a: b for a, b in zip(t.id, f2)}; y2 = np.array([i[a] for a in DD["id"]]); w = p > .8; x = DD["x"][w]; y = y2[w] / 10; print("phi2 spread %.1f deg" % y2[w].std()); th = np.radians(r["theta"]); fr = -np.sin(th) * DD["al"] + np.cos(th) * DD["ac"]; efr = np.sqrt((np.sin(th) * DD["ea"])**2 + (np.cos(th) * DD["eb"])**2 - 2 * np.sin(th) * np.cos(th) * DD["cab"])
for lab, X in (("phi1 only", np.stack([x * 0 + 1, x, x * x], 1)), ("phi1 and phi2", np.stack([x * 0 + 1, x, x * x, y, x * y, y * y], 1))):
    for nm, v, e in (("sight", DD["V"], DD["eV"]), ("free", fr, efr), ("across", DD["ac"], DD["eb"])):
        v, e, g = v[w], e[w], np.ones(w.sum(), bool)
        for _ in range(8): q = v - X @ np.linalg.lstsq(X[g], v[g], rcond=None)[0]; g = np.abs(q) < 3.5 * q[g].std()
        s = np.sqrt(q[g].var() - (e[g]**2).mean()); print("  %-14s %-6s %.1f +- %.1f" % (lab, nm, s, s / np.sqrt(2 * g.sum())))
