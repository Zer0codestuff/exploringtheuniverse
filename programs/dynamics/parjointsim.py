"""Goal G: chance of the bad masses of the best two-channel model: 300 made-up samples of 80 masses drawn from that model, each with the error (chain shape) of a real pair and the 0.02 zero point, through the same statistic. -> jointsim.out"""
import sys; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parfinal as F, parfinal2 as F2, parmodel as P, parjointfit as J
F.g = np.random.default_rng(11); s = F.setup(*F.parents("A"), F2.DY["base"], .7, 1., .6); mf = np.where(s["no"], P.ifmr(s["Mg0"]), s["mc"]); af = F.final(s, "mix", 3., 1.5); g = np.random.default_rng(3); L0 = J.Lc.copy(); X = J.X; md = np.array([np.median(J.younger(i)) for i in J.m.source_id]); sd = np.array([np.subtract(*np.percentile(J.younger(i), [84, 16])) / 2 for i in J.m.source_id]); print("median error of one mass %.3f" % np.median(sd))
def stat(L):
    J.Lc = L; B = sum(min(-2 * np.log(L[j] @ (lambda d: d / d.sum() * .97 + .03 / len(X))(np.exp(-.5 * ((X - mu) / w)**2))).sum() for mu in np.arange(.44, .66, .01) for w in (.03, .05, .07)) for j in J.IG); return J.mass2(mf, af) - B
o = stat(L0); r = []
for t in range(300):
    L = np.zeros_like(L0)
    for (a, b), j in zip(zip(J.MB[:-1], J.MB[1:]), J.IG):
        pool = mf[(af > a) & (af < b)]
        for i in j: tr = g.choice(pool) - .02 + g.normal(0, .02) + g.normal(0, sd[i]); L[i] = np.interp(X - (tr - md[i]), X, L0[i], left=1e-4, right=1e-4)
    r.append(stat(L))
r = np.array(r); print("two channels, alpha lambda 3, q 1.5: masses %.1f; made-up: median %.1f, 95%% %.1f, largest %.1f; chance %.3f" % (o, np.median(r), np.percentile(r, 95), r.max(), (r >= o).mean()))
