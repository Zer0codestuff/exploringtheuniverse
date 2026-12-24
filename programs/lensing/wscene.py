"""Motion and light curves of the two points for the pairs of the wide sample (wpairs.csv). usage: wscene.py [min share]"""
import sys; f0 = float(sys.argv[1]) if len(sys.argv) > 1 else .1; sys.path[:0] = [".", "programs/lensing"]; sys.argv = ["x", "none"]; import warnings; warnings.simplefilter("ignore"); import numpy as np, pandas as pd, qsoscene as S
w = pd.read_csv("data/lensing/qso/wpairs.csv"); w = w[w.f >= f0]; O = []
for r in w.itertuples():
    try: o, s = S.report(r.source_id, r.sep * np.sin(np.radians(r.pa)), r.sep * np.cos(np.radians(r.pa)), r.f, str(r.source_id))
    except Exception as x: print(r.source_id, repr(x)[:80]); continue
    l = s.lc; o["corr"] = np.corrcoef(l.F1, l.F2)[0, 1]; O.append(dict(o, G=r.raw_g_mean_mag, z=r.redshift_qsoc, ra=r.ra, dec=r.dec)); l.to_csv(f"data/lensing/qso/hst/../wlc_{r.source_id}.csv", index=False)
o = pd.DataFrame(O); o["sig"] = np.hypot(o.dpmE, o.dpmN) / o.epm; o.to_pickle("data/lensing/qso/wscene.pkl"); print(o[["source_id", "ra", "dec", "G", "z", "n", "rchi", "sep", "pa", "share", "dpmE", "dpmN", "epm", "sig", "rmsA", "errA", "rmsB", "errB", "chiR", "corr", "rmsR"]].round(2).to_string())
