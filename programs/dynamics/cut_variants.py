"""Goal K, after the opening: other windows, host mass scale, lower edge. Same code as the opening, windows free."""
import cut_open as O, cut_md as C; from cut_md import *; import numpy as np
g = O.g; d0 = O.d; import pandas as pd
def mat(h, w, nor, lim=-.10, third=.05, off=0., n=80000, kinds=("cut", "normal")):
    z = h.sample(n, replace=True, random_state=1); i = g.choice(np.flatnonzero((O.mq > .3) & (O.mq < .48) & np.isfinite(O.rq)), n); T = []
    for k in kinds:
        ms = g.uniform(w[0], w[1], n) if k == "cut" else wdmass(n, g, k); M = z.m1.values * np.exp(off + .03 * g.normal(size=n)); age = g.random(n) * 9e9; W = COOL3(np.c_[np.clip(ms, .3, 1.2), np.log10(np.clip(age, 3e6, None))]); a5 = 5 * np.log10(z.parallax.values) - 10; f = 10**(-.4 * (W - np.c_[z.phot_g_mean_mag, z.phot_bp_mean_mag, z.phot_rp_mean_mag] - a5[:, None])); l = f[:, 0]; q = g.random(n) < third; b = M * g.uniform(.3, 1, n); Mt = np.where(q, M * .93 + b * .8, M); a = np.abs(ms / (ms + Mt) - l / (1 + l)) * (ms + Mt)**(1 / 3) * z.Py.values**(2 / 3) * z.parallax.values + z.sa.values * g.normal(size=n); m2 = comp((a / z.parallax.values)**3 / z.Py.values**2, z.m1.values, 40); ok = O.rq[i] - 2.5 * np.log10((1 + f[:, 1]) / (1 + f[:, 2])) > lim; T.append([((m2 > np.maximum(w[0], wlow(z.m1.values))) & (m2 < w[1]) & ok).mean(), ((m2 > nor[0]) & (m2 < nor[1]) & ok).mean()])
    return np.array(T).T
for sc in (1., .95, 1.05):
    h = d0[(d0.m1 < .48) & (d0.blue > -.1)].copy(); h["m1"] *= sc; h["m2"] = comp((h.a0 / h.parallax)**3 / h.Py**2, h.m1); h["wl"] = wlow(h.m1); y = h.m2[h.m2.between(.50, .70)]; c = np.histogram(h.m2, np.arange(.28, .80, .02))[0]; print(f"host masses x {sc}: counts per 0.02 from 0.28", c.tolist(), "median of 0.50 to 0.70:", round(y.median(), 3), "robust width", round(1.4826 * (y - y.median()).abs().median(), 3))
    for w, nor in (((.30, .47), (.52, .75)), ((.36, .47), (.52, .75)), ((.36, .45), (.52, .75)), ((.30, .45), (.52, .75))):
        r = []
        for P in ((.3, 1), (1, 2), (.3, 5.5)): x = h[h.Py.between(*P)]; nc, nn = int(((x.m2 > np.maximum(w[0], x.wl)) & (x.m2 < w[1])).sum()), int(x.m2.between(*nor).sum()); s = O.share(nc, nn, mat(x, w, nor)); r.append(f"P {P[0]}-{P[1]}: {nc}/{nn} share {s[0]:.3f} (limit {s[4]:.3f})")
        print("   window", w, " | ".join(r), flush=True)
