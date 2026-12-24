"""Round 9: sum of both sides against the window size and the model kick (blind). Known tails must appear."""
import sys, numpy as np; sys.path.insert(0, "programs/clusters/src"); import tail as T, tailrun as Q
from concurrent.futures import ProcessPoolExecutor
def f(n):
    i = T.C.index[T.C.Name == n][0]; o = []
    for kick, pw, vw, sh in ((.4, 12, .8, 5), (.4, 20, 1.5, 7), (.4, 30, 2.5, 10), (1., 12, .8, 5), (1., 20, 1.5, 7), (1., 30, 2.5, 10)):
        T.PAR.update(kick=kick, posw=float(pw), velw=vw, shift=float(sh)); r = Q.go(i, np.random.default_rng(1)); o.append("%5.0f/%4.0f(%.2f)" % (r["N"].sum() - r["B"].sum(), r["B"].sum(), r["comp"].mean()))
    return "%-13s" % n + " ".join(o)
print("signal/field(kept) for kick, window: .4: 12pc .8 | 20 1.5 | 30 2.5 || 1.0: same", flush=True)
with ProcessPoolExecutor(2) as ex:
    for l in ex.map(f, ["Melotte_25", "Melotte_111", "NGC_2632", "NGC_752", "Melotte_22", "Blanco_1", "COIN-Gaia_13", "NGC_3532", "NGC_2516", "Alessi_12"]): print(l, flush=True)
