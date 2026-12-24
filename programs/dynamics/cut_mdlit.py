"""Before the freeze: window matrix for hosts of 0.30 to 0.48 with the light of the white dwarfs; no companion mass of a real star is used."""
import cut_md as C; from cut_md import *
g = np.random.default_rng(6); d = C.hosts(); d = d[d.base].copy(); d["S"] = s38(d); d = d[d.S > S0]; h = d[d.m1 < .48]; print("orbits with S38 > 20:", len(d), "| hosts 0.30 to 0.48:", len(h), "| by period", np.histogram(h.Py, [.3, 1, 2, 3, 5.5])[0], "| G 5/50/95%", h.phot_g_mean_mag.quantile([.05, .5, .95]).round(1).tolist()); z = h.sample(300000, replace=True, random_state=1)
for nm, kw in (("base", {}), ("stripped cool 2x slower", dict(slow=2.)), ("3x slower", dict(slow=3.)), ("ages to 5 Gyr", dict(tmax=5.)), ("host mass scatter 8%", dict(sm=.08)), ("host masses 5% lower", dict(off=-.05)), ("host masses 5% higher", dict(off=.05)), ("no third stars", dict(third=0.)), ("third stars 15%", dict(third=.15))):
    R = []
    for k in ("normal", "cut"): m2, s, l = observe_lit(z, wdmass(len(z), g, k), g, **kw); R.append([round(float(x), 4) for x in (((m2 > wlow(z.m1)) & (m2 < .47)).mean(), ((m2 > .52) & (m2 < .75)).mean(), ((m2 > .47) & (m2 < .52)).mean(), (m2 < .3).mean(), (l > .05).mean())])
    print(f"{nm:26s} normal -> cut window {R[0][0]}, normal window {R[0][1]}, gap {R[0][2]}, below {R[0][3]}, light > 5% {R[0][4]} | stripped -> cut {R[1][0]}, normal {R[1][1]}, gap {R[1][2]}, below {R[1][3]}")
