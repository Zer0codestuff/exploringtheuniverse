"""Stack of the velocities of all eccentric dark companions (e > 0.3) by mass, single stars too faint for a test of their own; null: the same velocities against the orbits of other stars of the group"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import gamsrv as R, gamsfit as G; from multiprocessing import Pool; D = G.D
if __name__ == "__main__":
    d = G.sample(); d = d[d.radial_velocity.notna() & (d.group == "heavy")]; V = R.rv(pd.read_parquet(D + "gams_rv.parquet")); r = pd.read_parquet(D + "gamsrv.parquet").set_index("source_id"); ok = [i for i in d.source_id if i in r.index and r.j[i] < .5 and abs(r.ef[i] - r.e[i]) < .15]; d = d[d.source_id.isin(ok)].set_index("source_id"); g = np.random.default_rng(0)
    A = {nm: d[d.m2.between(lo, hi) & (d.e > .3)].index.tolist() for nm, lo, hi in (("0.80-1.20", .8, 1.2), ("1.20-2.50", 1.2, 2.5))}; T = [(i, d.P[i], V[i], i) for a in A.values() for i in a]
    for k in range(4):
        for a in A.values(): b = np.roll(a, k + 1); T += [(int(o), d.P[o], V[i], (i, k)) for i, o in zip(a, b)]
    with Pool(3) as p: X = [x for x in p.imap_unordered(R.prof1, T, chunksize=4) if x]
    real = {x[0]: x[2] for x in X if not isinstance(x[1], tuple)}; null = {x[1]: x[2] for x in X if isinstance(x[1], tuple)}; pd.to_pickle((real, null, A), D + "gamsstack.pkl")
    for nm, a in A.items():
        for sub, w in (("all", a), ("single stars undecided", [i for i in a if not (r.es[i] < .25 and r.dl[i] > 8)])):
            w = [i for i in w if i in real]; s, L = R.stack([real[i] for i in w]); k = L.argmax(); ci = s[L > L[k] - .5]; print(nm, sub, len(w), "stars: common s %.1f (%.1f to %.1f), ln L gain over 0: %.1f, s = 1 against best %.1f | null gains at s = 1:" % (s[k], ci[0], ci[-1], L[k], L[10] - L[k]), [round(float(R.stack([null[(i, q)] for i in w if (i, q) in null])[1][10]), 1) for q in range(4)], "real at 1: %.1f" % L[10])
