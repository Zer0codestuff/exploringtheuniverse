"""J0127-3037: is the different flux ratio of its 38 visits in October to December 2014 real? A constant pair (93.5 mas, share 0.485) is put into ordinary quasars with many visits before 2015 and measured the same way."""
import sys; sys.path[:0] = [".", "programs/lensing"]; sys.argv = ["x", "none"]; import warnings; warnings.simplefilter("ignore"); import numpy as np, pandas as pd, qsoscene as S, qsoimg as Q, qsoinj as I
rd = Q.read; L = pd.concat([pd.read_csv("data/lensing/qso/list2.csv"), pd.read_csv("data/lensing/qso/list3.csv")]); R = []; rg = np.random.default_rng(1)
for s in L[L.kind == "c"].source_id:
    if not I.ex(s): continue
    d = rd(s)
    if not d: continue
    q = Q.Src(d, S.T); t = np.array([d[2][q.tr == i, 4].mean() for i in range(q.nt)])
    e = t < -2.5
    if e.sum() < 8 or (~e).sum() < 15: continue
    pa0 = np.angle(np.exp(1j * q.th[e]).mean())
    for sg in (0, np.pi):
        pa = pa0 + sg + rg.normal(0, .15); y = I.inject(d, q, 93.5, .485, pa, rg); Q.read = lambda x: y
        try: o, z = S.report(s, 93.5 * np.sin(pa), 93.5 * np.cos(pa), .485)
        except Exception as x: Q.read = rd; continue
        Q.read = rd; l = z.lc; r = np.log(l.F2 / l.F1); a = l.t < -2.5
        if a.sum() > 5 and (~a).sum() > 5: R.append((s, int(sg > 0), a.sum(), (~a).sum(), r[a].median() - r[~a].median(), 1.25 * np.hypot(r[a].std() / a.sum() ** .5, r[~a].std() / (~a).sum() ** .5), o["chiR"])); print(*np.round(R[-1], 3), flush=True)
R = np.array(R); d = R[:, 4]; print("tests", len(R), "ln ratio early minus late: mean %.3f, scatter %.3f, largest %.3f; J0127: %.3f" % (d.mean(), d.std(), np.abs(d).max(), np.log(.846 / 1.0)))
for g in (0, 1): k = R[:, 1] == g; print("  B ahead" if g == 0 else "  B behind", k.sum(), "mean %.3f +- %.3f" % (d[k].mean(), d[k].std() / k.sum() ** .5))
