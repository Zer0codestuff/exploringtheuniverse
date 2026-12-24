"""Round 9: first technical test on a part of the sky: injected tails and FAKE clusters only."""
import sys, time, numpy as np; sys.path.insert(0, "programs/clusters/src"); import tail as T, tailrun as Q
e = T.near()
for n in ("NGC_752", "NGC_2632", "Melotte_111", "NGC_1662", "NGC_2281", "NGC_1039"):
    i = T.C.index[T.C.Name == n][0]; r = T.C.loc[i]; ra, de = np.radians([r.RA_ICRS, r.DE_ICRS]); u = np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]); print(n, "D %.0f" % r.dist50, "stars within 3 deg", int((e["u"] @ u > np.cos(.0524)).sum()), flush=True); rng = np.random.default_rng(i)
    for a, s, f in Q.fakes(i, rng)[:4]:
        t = time.time(); o = Q.go(i, rng, s, f); q = Q.go(i, rng, s, f, 0., 120); print("  %-10s N %s field %s +- %s kept %s thr %d | injected %s found %s  %.1fs" % (a, o["N"], o["B"].round(1), o["Bsd"].round(1), o["comp"].round(2), o["th"], q["true"], ((q["N"] - o["N"]) / o["comp"]).round(0), time.time() - t), flush=True)
