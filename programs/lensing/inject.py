"""Injection-recovery for the all-sky scan: dark-lens events (with annual parallax) added to real single-looking stars.
Usage: inject.py seed nstars out.parquet"""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky"]
import store, scan
def inject(t, th, w, pE, pN, t0, tE, u0, phi, piE, thE):
    x = (t - t0) / tE; s, c = np.sin(phi), np.cos(phi); uE = x * s + u0 * c - piE * pE; uN = x * c - u0 * s - piE * pN; k = thE / (uE ** 2 + uN ** 2 + 2)
    return w + np.sin(th) * uE * k + np.cos(th) * uN * k
if __name__ == "__main__":
    g = np.random.default_rng(int(sys.argv[1])); N = int(sys.argv[2]); nm = store.names(); out = []
    while len(out) < N:
        d, s = store.load(g.choice(nm)); ix = g.permutation(len(s))[:400]
        for i in ix:
            a, b = d["o"][i], d["o"][i + 1]; j = np.arange(a, b); j = j[(d["q"][j] & 96) == 0]
            if len(j) < 30: continue
            j = j[np.argsort(d["t"][j])]; v = {k: d[k][j] for k in ("t", "th", "w", "s", "x", "fw", "pE", "pN")}
            base = scan.star(v["t"], v["th"], v["w"], v["s"], v["x"], v["fw"], scan.GRID, scan.FREQ, 1e9, False)
            if not base[1] < 1.6 * len(j): continue                                     # the injected star itself must look single
            M = np.exp(g.uniform(np.log(1), np.log(50))); DS = 1 / max(base[13], 0.1); DS = min(DS, 10); DL = DS * g.beta(2, 1.5); pr = 1 / DL - 1 / DS
            thE = np.sqrt(8.144 * M * pr); mu = np.exp(g.normal(np.log(6), .6)); tE = thE / mu; piE = pr / thE
            u0 = g.choice([-1, 1]) * g.uniform(0, 6); t0 = g.uniform(-2.93, 2.55); phi = g.uniform(-np.pi, np.pi)
            w = inject(v["t"], v["th"], v["w"], v["pE"], v["pN"], t0, tE, u0, phi, piE, thE)
            r = scan.star(v["t"], v["th"], w, v["s"], v["x"], v["fw"], scan.GRID, scan.FREQ, scan.PRE, False)
            out.append(np.r_[s.source_id[i] * 0 + i, s.g[i], M, DS, DL, thE, tE, piE, u0, t0, phi, base[1], r])
            if len(out) >= N: break
    c = ["i", "g", "M", "DS", "DL", "ithE", "itE", "ipiE", "iu0", "it0", "iphi", "c5base"] + scan.COLS
    pd.DataFrame(np.array(out), columns=c).to_parquet(sys.argv[3])
