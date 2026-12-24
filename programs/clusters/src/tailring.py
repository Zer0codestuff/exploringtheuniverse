"""Round 9: sum of both sides against the velocity shift at which the field is counted (blind), and the share of published tail stars that my selection catches."""
import sys, numpy as np; sys.path.insert(0, "programs/clusters/src"); import tail as T, tailrun as Q
from concurrent.futures import ProcessPoolExecutor
def f(n):
    i = T.C.index[T.C.Name == n][0]; o = []
    for sh in (4, 5, 6, 8, 11, 15): T.PAR.update(kick=.6, posw=18., velw=1.5, shift=float(sh)); r = Q.go(i, np.random.default_rng(1)); o.append("%4.0f" % r["B"].sum())
    return "%-13s N %4.0f | field at shift 4 5 6 8 11 15 km/s: %s" % (n, r["N"].sum(), " ".join(o))
if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex:
        for l in ex.map(f, ["Melotte_25", "Melotte_111", "NGC_2632", "NGC_752", "Melotte_22", "Blanco_1", "COIN-Gaia_13", "NGC_3532", "NGC_2516", "Alessi_12", "NGC_6475", "Ruprecht_147", "NGC_1662", "NGC_2281"]): print(l, flush=True)
