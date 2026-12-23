"""How do the light curves of a CONSTANT-ratio pair look at given separation, share and brightness? The pair is put into the windows of ordinary quasars of similar G. usage: lcinj.py <sep> <share> <pa deg> <Gmin> <Gmax> [n]"""
import sys; A = sys.argv[1:]; sys.path[:0] = [".", "programs/lensing"]; sys.argv = ["x", "none"]; import warnings; warnings.simplefilter("ignore"); import numpy as np, pandas as pd, qsoscene as S, qsoimg as Q, qsoinj as I
sep, f, pa, g0, g1 = map(float, A[:5]); nm = int(A[5]) if len(A) > 5 else 14; rd = Q.read; L = pd.concat([pd.read_csv("data/lensing/qso/list2.csv"), pd.read_csv("data/lensing/qso/list3.csv")]).drop_duplicates("source_id").merge(pd.read_parquet("data/lensing/qso/S.parquet", columns=["source_id", "G", "ipd_gof_harmonic_amplitude", "ruwe"]), on="source_id"); L = L[L.G.between(g0, g1) & (L.ipd_gof_harmonic_amplitude < .25) & (L.ruwe < 1.12)]; print("quasars available", len(L)); R = []; rg = np.random.default_rng(1)
for s in L.source_id:
    if not I.ex(s): continue
    d = rd(s)
    if not d: continue
    q = Q.Src(d, S.T); p = np.radians(pa); y = I.inject(d, q, sep, f, p, rg); Q.read = lambda x: y
    try: o, z = S.report(s, sep * np.sin(p), sep * np.cos(p), f)
    except Exception as x: Q.read = rd; print(s, str(x)[:60]); continue
    Q.read = rd; l = z.lc; R.append((o["chiR"], np.corrcoef(l.F1, l.F2)[0, 1], o["rmsA"], o["rmsB"], np.hypot(o["dpmE"], o["dpmN"]) / o["epm"], o["share"])); print(s, *np.round(R[-1], 2), flush=True)
    if len(R) >= nm: break
R = np.array(R); print("constant pairs: chiR median %.2f, max %.2f; correlation median %.2f, 10-90%% %.2f %.2f; motion/err median %.2f max %.2f" % (np.median(R[:, 0]), R[:, 0].max(), np.median(R[:, 1]), *np.percentile(R[:, 1], [10, 90]), np.median(R[:, 4]), R[:, 4].max()))
