"""Goal F, point 3: pairs hidden because the light centre does not move. (a) completeness against mass ratio and age ratio (Montreal cooling tables, DA); (b) near twins that still move a little (pull 0.01 to 0.1); (c) stars too bright for one white dwarf of their colour, with and without an orbit. dwdtwin.py tag ..."""
import sys, os, numpy as np, pandas as pd; sys.path.insert(0, "programs/dynamics"); import dwdr2 as R; from dwdfc import sma, D; from scipy.interpolate import RegularGridInterpolator as RG
np.set_printoptions(linewidth=170, precision=2, suppress=True); TG = sys.argv[1:]
def cool():
    ms = np.arange(.4, 1.01, .05); la = np.linspace(7.5, 10, 60); Z = []
    for m in ms:
        L = open(f"data/dynamics/cool/t/Table_Mass_{m:.2f}").read().split("\n"); r = []
        for l in L[2:]:
            x = l.split()
            if len(x) != 49: break
            r.append((np.log10(max(float(x[-1]), 1)), float(x[37])))
        r = np.array(sorted(r)); Z.append(np.interp(la, r[:, 0], r[:, 1]))
    return RG((ms, la), np.array(Z), bounds_error=False, fill_value=None)
i = pd.concat([pd.read_parquet(D + f"inj2_{t}.parquet") for t in TG]); i["am"] = sma(i.P); i["A"] = R.pull(i)
det = lambda r, lo, hi: ((r.z > 14) & (r.e < .8) | (r.z > 22) & (r.e < .92)) & (r.A > lo) & (r.A <= hi) & (r.x2 < np.where(r.am > 1, 1e4, 5)) & (r.plx > 0)
ZN = {"0.1 to 0.6 AU": (.1, .6), "0.8 to 2.8 AU": (.8, 2.8)}; E = np.array([0, .01, .02, .03, .05, .075, .1, .125, .15, .2, .3, .6]); print("(a) accepted share by light-centre factor", E)
CO = {}
for n, (a, b) in ZN.items():
    k = i.ai.between(a, b) & (i.ei < .3); d = np.digitize(i.dq[k], E) - 1; CO[n] = [np.array([det(i[k], lo, .75)[d == j].mean() for j in range(len(E) - 1)]) for lo in (.1, .01)]; print("  ", n, "rule (pull > 0.1)", CO[n][0], "\n      with pull > 0.01", CO[n][1])
G = cool(); q = np.array([1., .95, .9, .8, .7, .6, .5]); ar = np.array([1., .9, .8, .6, .4, .2]); t1 = 9.2; print("light-centre factor; total mass 1.24, older star 1.6 Gyr old and the more massive one; columns: age of the younger / older", ar)
F = np.array([[(lambda m1, m2: (lambda l: abs(m2 / 1.24 - l / (1 + l)))(10**(-.4 * (G((m2, t1 + np.log10(x))) - G((m1, t1))))))(1.24 / (1 + y), 1.24 * y / (1 + y)) for x in ar] for y in q])
for y, f in zip(q, F): print(f"   mass ratio {y:.2f}: factor", f, "| accepted, valley, rule", np.interp(f, (E[1:] + E[:-1]) / 2, CO["0.8 to 2.8 AU"][0]), "| with pull > 0.01", np.interp(f, (E[1:] + E[:-1]) / 2, CO["0.8 to 2.8 AU"][1]))
s = pd.read_parquet(D + "ir.parquet"); s = s[s.bp_rp.notna()]; g = s[(s.parallax_error < .06) & (s.ruwe < 1.15)].sort_values("bp_rp"); md = g.MG.rolling(151, center=True, min_periods=30).median(); Q = pd.concat([R.stars(t) for t in TG]); Q = Q[(Q.plx5 > 9)]; m = s.set_index("source_id"); Q["bp_rp"] = Q.source_id.map(m.bp_rp); Q["over"] = np.interp(Q.bp_rp, g.bp_rp, md) - Q.source_id.map(m.MG); Q["orb"] = det(Q, .01, .75) if (Q.__setitem__("am", Q.a) is None) else 0; Q = Q[~Q.red & Q.bp_rp.between(-.5, 1.2)]
print("(b) orbits with pull 0.01 to 0.1, no infrared excess:"); x = Q[Q.orb & (Q.A <= .1) & Q.a.between(.1, 7)]; print(x[["source_id", "g", "a", "e", "A", "z", "over"]].sort_values("a").round(3).to_string(index=False))
for n, (a, b) in ZN.items(): k = Q.orb & Q.a.between(a, b); print("  ", n, "pull > 0.1:", (k & (Q.A > .1)).sum(), "of these too bright by 0.35:", (k & (Q.A > .1) & (Q.over > .35)).sum(), "| pull 0.01 to 0.1:", (k & (Q.A <= .1)).sum(), "too bright by 0.35:", (k & (Q.A <= .1) & (Q.over > .35)).sum())
no = Q[~Q.acc & ~(Q.orb & Q.a.between(.1, 7))]; print("(c) stars without orbit", len(no), "too bright by 0.35/0.5/0.6/0.65-0.9:", [(no.over > v).sum() for v in (.35, .5, .6)], no.over.between(.65, .9).sum(), "too faint by the same", [(no.over < -v).sum() for v in (.35, .5, .6)]); Q.to_parquet(D + "over.parquet")
