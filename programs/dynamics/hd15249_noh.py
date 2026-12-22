"""HD 15249 orbit without the Hipparcos main-grid data: Gaia + velocities + old positions (UCAC5, SPM4), then + Tycho-2 star-mapper position. Output data/dynamics/hd15249_noh_*.npz"""
import sys, numpy as np
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, hd15249 as Q, hd15249_old as O
from gdr4 import epochs as E
rv = J.rvget(E.fetch([Q.S], "EPOCH_PARAMETERS_RVS_SINGLE")[Q.S]); row = lambda i: [[0, O.OBS[i][1] - 2017.5, 0, O.OBS[i][2], O.OBS[i][4]], [0, O.OBS[i][1] - 2017.5, 1, O.OBS[i][3], O.OBS[i][4]]]
sets = {"ground": sum([row(i) for i in (0, 1, 2)], []), "ground_tycho": sum([row(i) for i in (0, 1, 2, 3)], []), "all": sum([row(i) for i in (0, 1, 2, 3)], []) + Q.hip().tolist()}
def go(k):
    x = np.vstack([np.load(f"data/dynamics/hd15249_{n}.npz")["H"][::2000, :12] for n in ("GaiaastrometryRV", "Hipparcos")]); o, H = J.fit(Q.S, 13.29, .98, rv, H_=np.array(sets[k]), ns=4000, extra=list(x)); np.savez(f"data/dynamics/hd15249_noh_{k}.npz", H=H[::4]); A = H[:, 3] / H[:, 11] / np.exp(H[:, 0]) ** (2 / 3); D = H[::50]; return k, "lnL %.1f P %.1f [%.1f, %.1f] e %.2f plx %.2f f %.2f" % (o["lnL"], o["P"], o["P_lo"], o["P_hi"], o["e"], o["plx"], o["f"]), "f(m) dark %.3f [%.3f, %.3f]" % tuple(np.percentile(A ** 3, [50, 2.5, 97.5])), "M2 for M1 .98: %.2f [%.2f, %.2f]" % tuple(np.percentile([J.m2dark(a, .98) for a in A[::100]], [50, 2.5, 97.5]))
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(3) as ex: [print(*r, flush=True) for r in ex.map(go, sets)]
